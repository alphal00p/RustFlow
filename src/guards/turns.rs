//! Turns around a singular end point, and the regular part of the functions there.
use super::{is_finite, size};
use crate::{Error, Result};
use rug::{Complex, Float, Rational, float::Constant};
use serde::{Deserialize, Serialize};
use std::io::Write;
use std::path::{Path, PathBuf};

/// A singular power `x^(exponent + slope eps)`, up to integers in the exponent. If it comes
/// with `log(x)^k`, name it `k + 1` times.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct SingularPower {
    exponent: String,
    slope: String,
}

impl SingularPower {
    pub fn new(exponent: impl Into<Rational>, slope: impl Into<Rational>) -> Self {
        let text = |value: Rational| value.to_string();
        Self {
            exponent: text(exponent.into()),
            slope: text(slope.into()),
        }
    }

    /// The factor of one turn at this value of `eps`, and one minus the factor.
    fn factor(&self, eps: &Rational, bits: u32) -> Result<(Complex, Complex)> {
        let number = |text: &String| {
            text.parse::<Rational>()
                .map_err(|_| Error::InvalidInput(format!("{text} is no exact exponent")))
        };
        let power = number(&self.exponent)? + number(&self.slope)? * eps;
        if *power.denom() == 1 {
            return Err(Error::InvalidInput(format!(
                "the power {self} is an integer for eps = {eps}: a turn does not show it"
            )));
        }
        let angle = Float::with_val(bits, Constant::Pi) * 2u32 * Float::with_val(bits, &power);
        let (sin, cos) = angle.sin_cos(Float::new(bits));
        let factor = Complex::with_val(bits, (cos, sin));
        let missing = Complex::with_val(bits, 1u32 - &factor);
        Ok((factor, missing))
    }
}

impl std::fmt::Display for SingularPower {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "x^({} + {} eps)", self.exponent, self.slope)
    }
}

/// What one turn left behind.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct TurnRecord {
    /// The first turn is 1.
    pub turn: usize,
    /// `log2` of the largest tail of a series of this turn over its largest term. As text, so
    /// that a number that is none is written too.
    pub tail_log2: String,
    /// The largest tail that is accepted.
    pub limit_log2: f64,
    pub accepted: bool,
}

/// A file with one line for every turn, also for those that are refused.
#[derive(Debug)]
pub struct TurnLog {
    path: PathBuf,
    file: std::fs::File,
}

impl TurnLog {
    /// Write at the end of `path`; what is there stays.
    pub fn append(path: &Path) -> Result<Self> {
        let file = std::fs::OpenOptions::new()
            .create(true)
            .append(true)
            .open(path);
        let failed = |error| Error::Cache(format!("turn log {}: {error}", path.display()));
        Ok(Self {
            file: file.map_err(failed)?,
            path: path.into(),
        })
    }

    fn write(&mut self, record: &TurnRecord) -> Result<()> {
        let mut line = serde_json::to_string(record).expect("a record is text and numbers");
        line.push('\n');
        let written = self.file.write_all(line.as_bytes());
        written
            .and_then(|()| self.file.sync_data())
            .map_err(|error| Error::Cache(format!("turn log {}: {error}", self.path.display())))
    }
}

/// The regular part of one function in one lane.
#[derive(Clone, Debug, PartialEq)]
pub enum Regular {
    /// Two sets of turns agree on it.
    Value(Complex),
    /// It is smaller than what rounding leaves of the singular parts, `2^below_log2`. It can be
    /// zero, but nothing here shows that; it is never given as the value zero. A function that is
    /// exactly zero in all vectors, perhaps because it was never filled in, has minus infinity.
    BelowNoise { below_log2: f64 },
    /// It is larger than that, but fewer of its bits are certain than were asked for. No
    /// missing power shows above `2^noise_log2`.
    NearNoise { noise_log2: f64 },
}

/// Numbers in a state file: precision and hexadecimal digits of real and imaginary part.
type Text = [(u32, String); 2];

#[derive(Serialize, Deserialize)]
struct Stored {
    vectors: Vec<Vec<Vec<Text>>>,
    records: Vec<TurnRecord>,
}

/// The vectors before the first and after every turn on one circle, `[lane][function]`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(try_from = "Stored", into = "Stored")]
pub struct Turns {
    vectors: Vec<Vec<Vec<Complex>>>,
    records: Vec<TurnRecord>,
}

impl From<Turns> for Stored {
    fn from(turns: Turns) -> Self {
        let text = |value: &Complex| {
            [value.real(), value.imag()].map(|part| (part.prec(), part.to_string_radix(16, None)))
        };
        let lane = |lane: &Vec<Complex>| lane.iter().map(text).collect();
        let vector = |lanes: &Vec<Vec<Complex>>| lanes.iter().map(lane).collect();
        Self {
            vectors: turns.vectors.iter().map(vector).collect(),
            records: turns.records,
        }
    }
}

impl TryFrom<Stored> for Turns {
    type Error = Error;

    /// The same tests as when the turns were made.
    fn try_from(stored: Stored) -> Result<Self> {
        let part = |(bits, text): &(u32, String)| match Float::parse_radix(text, 16) {
            Ok(value) if (1..1 << 24).contains(bits) => Ok(Float::with_val(*bits, value)),
            _ => Err(Error::Cache("a stored turn has no numbers".into())),
        };
        let number = |[re, im]: &Text| Ok(Complex::from((part(re)?, part(im)?)));
        let lane = |lane: &Vec<Text>| lane.iter().map(number).collect::<Result<Vec<_>>>();
        let vector = |lanes: &Vec<Vec<Text>>| lanes.iter().map(lane).collect::<Result<Vec<_>>>();
        let mut vectors = stored.vectors.iter().map(vector);
        let first = vectors
            .next()
            .ok_or_else(|| Error::Cache("stored turns without a start".into()))??;
        let mut turns = Self::new(first)?;
        if vectors.len() != stored.records.len() {
            return Err(Error::Cache("stored turns without their tails".into()));
        }
        for (vector, record) in vectors.zip(stored.records) {
            let tail = record.tail_log2.parse().unwrap_or(f64::NAN);
            turns.take(vector?, tail, record.limit_log2, |_| Ok(()))?;
        }
        Ok(turns)
    }
}

impl Turns {
    /// Start with the vector on the circle, before any turn.
    pub fn new(start: Vec<Vec<Complex>>) -> Result<Self> {
        let functions = start.first().map_or(0, Vec::len);
        if functions == 0 {
            return Err(Error::InvalidInput("turns of no functions".into()));
        }
        let turns = Self {
            vectors: vec![],
            records: vec![],
        };
        turns.check(&start, start.len(), functions)?;
        Ok(Self {
            vectors: vec![start],
            records: vec![],
        })
    }

    fn check(&self, vector: &[Vec<Complex>], lanes: usize, functions: usize) -> Result<()> {
        let turn = self.vectors.len();
        if vector.len() != lanes || vector.iter().any(|lane| lane.len() != functions) {
            return Err(Error::InvalidInput(format!(
                "the vector after turn {turn} has other lanes or functions than the first"
            )));
        }
        if vector.iter().flatten().any(|value| !is_finite(value)) {
            return Err(Error::Numerical(format!(
                "the vector after turn {turn} is not finite"
            )));
        }
        Ok(())
    }

    /// Add the vector after one more turn. `tail_log2` is the largest tail of a series of this
    /// turn over its largest term. The line in `log` is written first; then a tail above
    /// `limit_log2`, one that is no number, or a limit that is not finite refuses the turn.
    pub fn push(
        &mut self,
        vector: Vec<Vec<Complex>>,
        tail_log2: f64,
        limit_log2: f64,
        log: &mut TurnLog,
    ) -> Result<()> {
        self.take(vector, tail_log2, limit_log2, |record| log.write(record))
    }

    fn take(
        &mut self,
        vector: Vec<Vec<Complex>>,
        tail_log2: f64,
        limit_log2: f64,
        write: impl FnOnce(&TurnRecord) -> Result<()>,
    ) -> Result<()> {
        let first = &self.vectors[0];
        let shape = self.check(&vector, first.len(), first[0].len());
        // False if one of them is no number.
        let small = limit_log2.is_finite() && tail_log2 <= limit_log2;
        let record = TurnRecord {
            turn: self.vectors.len(),
            tail_log2: tail_log2.to_string(),
            limit_log2,
            accepted: small && shape.is_ok(),
        };
        write(&record)?;
        shape?;
        if !small {
            return Err(Error::Accuracy(format!(
                "turn {} is refused: tail 2^{tail_log2:.1}, limit 2^{limit_log2:.1}, which has \
                 to be finite; if the tail is too large, a pole of the matrix lies near this \
                 circle: take another one",
                record.turn
            )));
        }
        self.vectors.push(vector);
        self.records.push(record);
        Ok(())
    }

    /// How many turns there are.
    pub fn count(&self) -> usize {
        self.records.len()
    }

    pub fn records(&self) -> &[TurnRecord] {
        &self.records
    }

    /// The part of every function without the singular `powers`, `[lane][function]`, for the
    /// values of `eps` of the lanes.
    ///
    /// With `T` for one turn it is `prod_w (T - w) / (1 - w)` on the vectors, with one factor
    /// `w` for each power. That takes one turn for every power, and this needs **one more**: a
    /// power that is not named changes between the first and the second set of turns. If it is
    /// `x^(+-eps)`, the one that changes least, the error of the value is the change over
    /// `|1 - exp(2 pi i eps)|`; this estimate has to be below `2^-bits` of the value. If it is
    /// not, and more than the noise, a power is missing or the vectors are not good enough, and
    /// there is no value for any function.
    ///
    /// **The estimate holds for one missing power.** Several that nearly cancel each other at
    /// small `eps`, as poles in `eps` do, change by a factor of about `2 pi eps` less for each
    /// one more. With 60 bits asked for, two leave an error of `2^-53.4` at `eps = 1/601` and of
    /// `2^-32.8` at `10^-9`, three `2^-46.8` and `2^-5.5`. Ask for `log2(1 / (2 pi |eps|))` more
    /// `bits` for each further power that could be missing.
    ///
    /// If powers are named and one turn changes no function by more than the noise, this is
    /// refused: the circle misses the end point, the turn was not made, or no function has such
    /// a power above the noise. In the last case the turns can be right: do not name a power
    /// that is not there. Without named powers no change is what a regular vector does, and
    /// nothing shows the difference.
    ///
    /// `noise_bits` is how many bits of the vectors are good, relative to the largest size of
    /// each function. More than the recorded tails allow is refused. **Below that it is taken on
    /// trust**: the tails say nothing about rounding, the start vector or the matrix. If it is
    /// too large, a turn that was not made can look like one that changed something, and the
    /// value then contains the singular part. A regular part below the noise is
    /// [`Regular::BelowNoise`], one with fewer than `bits` bits above it
    /// [`Regular::NearNoise`]; the other functions still have their values.
    pub fn regular_part(
        &self,
        powers: &[SingularPower],
        eps: &[Rational],
        bits: u32,
        noise_bits: u32,
    ) -> Result<Vec<Vec<Regular>>> {
        if eps.len() != self.vectors[0].len() {
            return Err(Error::InvalidInput(
                "the regular part needs the value of eps of every lane".into(),
            ));
        }
        if self.count() < powers.len() + 1 {
            return Err(Error::InvalidInput(format!(
                "{} singular powers need {} turns, one of them to show that no power is \
                 missing; there are {}",
                powers.len(),
                powers.len() + 1,
                self.count()
            )));
        }
        for record in &self.records {
            let tail = record.tail_log2.parse().unwrap_or(f64::NAN);
            // Also refused if the tail is no number.
            let allowed = f64::from(noise_bits) <= -tail;
            if !allowed {
                return Err(Error::Accuracy(format!(
                    "no regular part: the vectors are said to have {noise_bits} good bits, but \
                     turn {} has a tail of 2^{tail:.1}, which does not allow so many",
                    record.turn
                )));
            }
        }
        let lanes = eps.iter().enumerate();
        lanes
            .map(|(lane, eps)| self.regular_lane(powers, lane, eps, bits, noise_bits))
            .collect()
    }

    fn regular_lane(
        &self,
        powers: &[SingularPower],
        lane: usize,
        eps: &Rational,
        bits: u32,
        noise_bits: u32,
    ) -> Result<Vec<Regular>> {
        let values = self.vectors.iter().flat_map(|vector| &vector[lane]);
        let long = values.map(|value| value.prec().0).max().unwrap_or(64) + 64;
        let factors = powers.iter().map(|power| power.factor(eps, long));
        let factors = factors.collect::<Result<Vec<_>>>()?;
        // Every turn has to change some function, relative to the largest size of that function.
        let size_of = |function: usize| {
            let sizes = self
                .vectors
                .iter()
                .map(|vector| size(&vector[lane][function]));
            sizes.fold(f64::NEG_INFINITY, f64::max)
        };
        let still = |(turn, pair): (usize, &[Vec<Vec<Complex>>])| {
            let same = |(function, (a, b)): (usize, (&Complex, &Complex))| {
                let change = size(&Complex::with_val(long, b - a));
                change <= size_of(function) - f64::from(noise_bits)
            };
            let mut both = pair[0][lane].iter().zip(&pair[1][lane]).enumerate();
            both.all(same).then_some(turn + 1)
        };
        let still = self.vectors.windows(2).enumerate().find_map(still);
        if let (Some(turn), Some(power)) = (still, powers.first()) {
            return Err(Error::Accuracy(format!(
                "no regular part: turn {turn} changes no function for eps = {eps} by more than \
                 2^-{noise_bits} of its size, although {power} is named; the circle does not go \
                 around the end point, the turn was not made, or no function has such a power \
                 above the noise: then do not name it"
            )));
        }
        let least = SingularPower::new(0, 1).factor(eps, 64)?;
        let gain = -size(&least.1);
        let growth: f64 = factors.iter().map(|(_, missing)| 1.0 - size(missing)).sum();
        let functions = self.vectors[0][lane].len();
        let one = |function: usize| {
            let mut all: Vec<Complex> = self
                .vectors
                .iter()
                .map(|vector| Complex::with_val(long, &vector[lane][function]))
                .collect();
            for (factor, missing) in &factors {
                let next = all.windows(2).map(|pair| {
                    let rest = Complex::with_val(long, &pair[1] - &pair[0] * factor.clone());
                    rest / missing
                });
                all = next.collect();
            }
            // One value for every set of turns that follow each other.
            let change = all
                .windows(2)
                .map(|pair| size(&Complex::with_val(long, &pair[1] - &pair[0])));
            let change = change.fold(f64::NEG_INFINITY, f64::max) + gain;
            // Twice the error of one set of turns, which `growth` contains.
            let noise = size_of(function) + growth + 1.0 + gain - f64::from(noise_bits);
            if !all.iter().all(is_finite) {
                return Err(Error::Numerical(format!(
                    "no regular part: function {function} for eps = {eps} is not finite"
                )));
            }
            let value = all.swap_remove(0);
            let own = size(&value);
            let zero = own == f64::NEG_INFINITY;
            if !zero && change.max(noise) <= own - f64::from(bits) {
                return Ok(Regular::Value(value));
            }
            if change <= noise {
                return Ok(match own <= noise {
                    true => Regular::BelowNoise { below_log2: noise },
                    false => Regular::NearNoise { noise_log2: noise },
                });
            }
            Err(Error::Accuracy(format!(
                "no regular part: function {function} for eps = {eps} changes with the set of \
                 turns by 2^{:.1} of its size, the limit is 2^-{bits}; a singular power is \
                 missing, or the vectors have fewer than {noise_bits} good bits",
                change - own
            )))
        };
        (0..functions).map(one).collect()
    }
}
