//! Files with saved numbers that belong to one run only.
use crate::{Error, Result};
use serde::{Deserialize, Serialize, de::DeserializeOwned};
use serde_json::Value;
use sha2::{Digest, Sha256};
use std::collections::BTreeMap;
use std::io::{Read, Write};
use std::path::{Path, PathBuf};

const FORMAT: &str = "rustflow.run-state.v1";
/// Characters of a value in a message.
const SHOWN: usize = 60;

/// Everything that the numbers of a run depend on: all settings, the content of the inputs
/// and the program.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct RunIdentity {
    /// All settings, as the program read them. Leave out nothing because it "cannot matter":
    /// name it in [`StateFile::accept`] when it differs.
    pub settings: Value,
    /// SHA-256 of the content of every input, by a name of the caller.
    pub inputs: BTreeMap<String, String>,
    /// SHA-256 of the running program. Shared libraries are not contained in it.
    pub program: String,
}

fn hex(digest: impl AsRef<[u8]>) -> String {
    digest.as_ref().iter().map(|b| format!("{b:02x}")).collect()
}

fn digest_of(mut from: impl Read) -> std::io::Result<String> {
    let (mut hasher, mut buffer) = (Sha256::new(), vec![0; 1 << 16]);
    loop {
        match from.read(&mut buffer)? {
            0 => return Ok(hex(hasher.finalize())),
            count => hasher.update(&buffer[..count]),
        }
    }
}

fn named(path: &Path, what: &str) -> impl Fn(std::io::Error) -> Error {
    let text = format!("{}: {what}", path.display());
    move |error| Error::Cache(format!("{text}: {error}"))
}

impl RunIdentity {
    /// The settings of this run and the digest of the running program. Integers above 64 bits
    /// are refused: write them as text.
    pub fn new(settings: &impl Serialize) -> Result<Self> {
        // On Linux this is the running program even if its file was replaced since.
        let running = Path::new("/proc/self/exe");
        let path = match running.exists() {
            true => running.to_path_buf(),
            false => std::env::current_exe()?,
        };
        let program = std::fs::File::open(&path).and_then(digest_of);
        let program = program.map_err(named(&path, "the running program cannot be read"))?;
        let wrong = |why: String| Error::InvalidInput(format!("settings of a run: {why}"));
        // An integer above 64 bits is an error here; through text it would be rounded.
        let settings = serde_json::to_value(settings).map_err(|error| wrong(error.to_string()))?;
        let back = serde_json::from_str::<Value>(&settings.to_string());
        if back.map_err(|error| wrong(error.to_string()))? != settings {
            return Err(wrong("they do not come back from text unchanged".into()));
        }
        Ok(Self {
            settings,
            inputs: BTreeMap::new(),
            program,
        })
    }

    /// Add the content of a file. A name that was used before is refused.
    pub fn with_file(self, name: &str, path: &Path) -> Result<Self> {
        let digest = std::fs::File::open(path).and_then(digest_of);
        let digest = digest.map_err(named(path, "an input cannot be read"))?;
        self.with_digest(name, digest)
    }

    /// Add an input that is no file, for example the identity of a
    /// [`ConnectionSource`](crate::collocation::ConnectionSource).
    pub fn with_bytes(self, name: &str, bytes: &[u8]) -> Result<Self> {
        self.with_digest(name, hex(Sha256::digest(bytes)))
    }

    fn with_digest(mut self, name: &str, digest: String) -> Result<Self> {
        if self.inputs.insert(name.into(), digest).is_some() {
            return Err(Error::InvalidInput(format!(
                "the input {name} of a run is named twice"
            )));
        }
        Ok(self)
    }

    /// Places at which `other` differs, with both values.
    fn differences(&self, other: &Self) -> Vec<(String, String)> {
        let mut found = vec![];
        let of = |identity: &Self| serde_json::to_value(identity).expect("it is made of text");
        compare("", &of(self), &of(other), &mut found);
        found
    }
}

/// Collect the places at which two values differ, as `a/b/c`.
fn compare(place: &str, a: &Value, b: &Value, found: &mut Vec<(String, String)>) {
    let below = |key: &str| match place {
        "" => key.to_string(),
        _ => format!("{place}/{key}"),
    };
    if let (Value::Object(a), Value::Object(b)) = (a, b) {
        let keys: std::collections::BTreeSet<_> = a.keys().chain(b.keys()).collect();
        for key in keys {
            match (a.get(key), b.get(key)) {
                (Some(a), Some(b)) => compare(&below(key), a, b, found),
                (Some(a), None) => found.push((below(key), format!("{}, not given now", short(a)))),
                (None, Some(b)) => {
                    found.push((below(key), format!("not in the file, now {}", short(b))))
                }
                (None, None) => {}
            }
        }
    } else if a != b {
        found.push((
            place.into(),
            format!("{} in the file, now {}", short(a), short(b)),
        ));
    }
}

fn short(value: &Value) -> String {
    let text = value.to_string();
    match text.char_indices().nth(SHOWN) {
        Some((end, _)) => format!("{}..", &text[..end]),
        None => text,
    }
}

/// What a state file held.
#[derive(Clone, Debug, PartialEq)]
pub struct Saved<T> {
    /// The name of the stage that wrote it.
    pub stage: String,
    pub content: T,
}

#[derive(Serialize, Deserialize)]
struct Body {
    identity: RunIdentity,
    /// Identities of earlier parts of the run that differ where the caller accepted it.
    earlier: Vec<RunIdentity>,
    stage: String,
    content: Value,
}

/// A file from which a run goes on after a stop.
///
/// Its first line has the digest of the rest, the rest the identity of the run and the
/// numbers. It is replaced as a whole, so a stop at any moment leaves the old or the new one.
#[derive(Clone, Debug)]
pub struct StateFile {
    path: PathBuf,
    identity: RunIdentity,
    accepted: Vec<String>,
    earlier: Vec<RunIdentity>,
}

impl StateFile {
    /// The state of the run `identity` at `path`; the file need not exist.
    pub fn new(path: impl Into<PathBuf>, identity: RunIdentity) -> Self {
        Self {
            path: path.into(),
            identity,
            accepted: vec![],
            earlier: vec![],
        }
    }

    /// Accept a file that differs at this place, for example `settings/threads` or `program`,
    /// and below it. The identity that it has is kept in every later state of the run, see
    /// [`Self::earlier`].
    pub fn accept(mut self, place: &str) -> Self {
        self.accepted.push(place.into());
        self
    }

    /// The identity of this run.
    pub fn identity(&self) -> &RunIdentity {
        &self.identity
    }

    /// Identities under which earlier parts of the numbers were made, if they differ from
    /// [`Self::identity`]. Write both beside a result.
    pub fn earlier(&self) -> &[RunIdentity] {
        &self.earlier
    }

    /// The saved numbers; `None` if there is no file. Refused is a file with any changed byte,
    /// and one from a run that differs at a place that is not accepted: the error names all
    /// of them.
    pub fn load<T: DeserializeOwned>(&mut self) -> Result<Option<Saved<T>>> {
        let text = match std::fs::read(&self.path) {
            Ok(text) => text,
            Err(error) if error.kind() == std::io::ErrorKind::NotFound => return Ok(None),
            Err(error) => return Err(named(&self.path, "the state cannot be read")(error)),
        };
        let refuse = |why: &str| Error::Cache(format!("state file {}: {why}", self.path.display()));
        let end = text.iter().position(|&byte| byte == b'\n');
        let (first, body) = text.split_at(end.ok_or_else(|| refuse("it has no first line"))?);
        let body = &body[1..];
        if first != format!("{FORMAT} {}", hex(Sha256::digest(body))).as_bytes() {
            return Err(refuse(
                "the digest in its first line does not belong to its content, or it has another \
                 format",
            ));
        }
        let body: Body =
            serde_json::from_slice(body).map_err(|error| refuse(&error.to_string()))?;
        let mut differences = body.identity.differences(&self.identity);
        let differs = !differences.is_empty();
        let covered = |place: &str| {
            let below = |a: &String| {
                place
                    .strip_prefix(a.as_str())
                    .is_some_and(|rest| rest.is_empty() || rest.starts_with('/'))
            };
            self.accepted.iter().any(below)
        };
        differences.retain(|(place, _)| !covered(place));
        if !differences.is_empty() {
            let all = differences
                .iter()
                .map(|(place, what)| format!("{place}: {what}"));
            let all = all.collect::<Vec<_>>().join("; ");
            return Err(refuse(&format!("it belongs to another run: {all}")));
        }
        let content = T::deserialize(body.content).map_err(|error| refuse(&error.to_string()))?;
        self.earlier = body.earlier;
        if differs && !self.earlier.contains(&body.identity) {
            self.earlier.push(body.identity);
        }
        Ok(Some(Saved {
            stage: body.stage,
            content,
        }))
    }

    /// Replace the file. A run that found a file has to [`load`](Self::load) it first.
    ///
    /// Content that would not come back equal is refused, and the old file stays: JSON has no
    /// NaN and no infinity. For this test the content is read back in memory, so it needs an
    /// owned type and room for a few copies.
    pub fn save<T>(&self, stage: &str, content: &T) -> Result<()>
    where
        T: Serialize + DeserializeOwned + PartialEq,
    {
        let failed = |error: serde_json::Error| Error::Cache(format!("a state: {error}"));
        let body = Body {
            identity: self.identity.clone(),
            earlier: self.earlier.clone(),
            stage: stage.into(),
            content: serde_json::to_value(content).map_err(failed)?,
        };
        let body = serde_json::to_string(&body).map_err(failed)?;
        let back =
            serde_json::from_str::<Body>(&body).and_then(|back| T::deserialize(back.content));
        if !back.is_ok_and(|back| back == *content) {
            return Err(Error::Cache(format!(
                "state file {}: the content of stage {stage} would not come back from the file \
                 as it is, for example because a number is not finite; nothing was written",
                self.path.display()
            )));
        }
        let mut name = self.path.clone().into_os_string();
        name.push(".new");
        let new = PathBuf::from(name);
        let write = || {
            let mut file = std::fs::File::create(&new)?;
            let digest = hex(Sha256::digest(body.as_bytes()));
            write!(file, "{FORMAT} {digest}\n{body}")?;
            file.sync_all()?;
            std::fs::rename(&new, &self.path)
        };
        write().map_err(named(&self.path, "the state cannot be written"))
    }
}
