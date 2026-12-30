//! Known functions around zero, planted faults in every input, and files with changed bytes.
use super::*;
use crate::Error;
use crate::collocation::{BlockPattern, SampleValues};
use rug::{Complex, Float, Rational, float::Constant};
use serde_json::json;
use std::path::PathBuf;

const BITS: u32 = 400;

/// A new folder for one test, removed at its end.
struct Folder(PathBuf);

impl Folder {
    fn new(name: &str) -> Self {
        let path =
            std::env::temp_dir().join(format!("rustflow-guards-{name}-{}", std::process::id()));
        std::fs::create_dir_all(&path).unwrap();
        Self(path)
    }

    fn file(&self, name: &str) -> PathBuf {
        self.0.join(name)
    }
}

impl Drop for Folder {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn eps() -> Vec<Rational> {
    [(1, 601), (-2, 701)].map(Rational::from).to_vec()
}

fn number(value: f64) -> Complex {
    Complex::with_val(BITS, value)
}

/// `x^(a + b eps) log(x)^k` with `log x = -1 + 2 pi i turn`.
fn power(a: (i32, i32), b: i32, k: u32, eps: &Rational, turn: u32) -> Complex {
    let angle = Float::with_val(BITS, Constant::Pi) * 2u32 * turn;
    let log = Complex::with_val(BITS, (-1, angle));
    let exponent = Rational::from(a) + Rational::from(eps * b);
    let mut out = (log.clone() * Float::with_val(BITS, exponent)).exp();
    for _ in 0..k {
        out *= &log;
    }
    out
}

/// Two functions: `3 + x^(-2 eps) + 5 x^(1/2 - eps)` and `x^(-2 eps) (1 + log x) / 7`.
fn vector(turn: u32) -> Vec<Vec<Complex>> {
    let lane = |eps: Rational| {
        let two = power((0, 1), -2, 0, &eps, turn);
        let half = power((1, 2), -1, 0, &eps, turn);
        let log = power((0, 1), -2, 1, &eps, turn);
        vec![
            number(3.0) + &two + half * 5u32,
            (two + log) / Float::with_val(BITS, 7),
        ]
    };
    eps().into_iter().map(lane).collect()
}

fn all_powers() -> Vec<SingularPower> {
    let half = Rational::from((1, 2));
    vec![
        SingularPower::new(0, -2),
        SingularPower::new(0, -2),
        SingularPower::new(half, -1),
    ]
}

fn turns(count: u32, log: &mut TurnLog) -> Turns {
    let mut turns = Turns::new(vector(0)).unwrap();
    for turn in 1..=count {
        turns.push(vector(turn), -300.0, -200.0, log).unwrap();
    }
    turns
}

#[test]
fn the_regular_part_is_found_and_a_zero_is_not_called_a_value() {
    let folder = Folder::new("regular");
    let mut log = TurnLog::append(&folder.file("turns")).unwrap();
    for count in [4, 6] {
        let turns = turns(count, &mut log);
        for lane in turns.regular_part(&all_powers(), &eps(), 200, 380).unwrap() {
            let Regular::Value(value) = &lane[0] else {
                panic!("{lane:?}")
            };
            assert!(size(&Complex::with_val(BITS, value - 3u32)) < -300.0);
            // The second function has no regular part.
            assert!(matches!(lane[1], Regular::BelowNoise { below_log2 } if below_log2 < -300.0));
        }
    }
}

#[test]
fn every_missing_power_is_refused() {
    let folder = Folder::new("missing");
    let mut log = TurnLog::append(&folder.file("turns")).unwrap();
    let turns = turns(5, &mut log);
    for missing in 0..3 {
        let mut powers = all_powers();
        powers.remove(missing);
        let error = turns.regular_part(&powers, &eps(), 60, 380).unwrap_err();
        assert!(
            error.to_string().contains("a singular power is missing"),
            "{error}"
        );
    }
    // A wrong one in place of the right one.
    for wrong in [(0, -1), (0, 2)] {
        let mut powers = all_powers();
        powers[2] = SingularPower::new(wrong.0, wrong.1);
        assert!(turns.regular_part(&powers, &eps(), 60, 380).is_err());
    }
    // One that is not there does no harm if there are turns enough.
    let mut powers = all_powers();
    powers.push(SingularPower::new(0, 3));
    assert!(turns.regular_part(&powers, &eps(), 200, 370).is_ok());
}

#[test]
fn a_weak_missing_power_is_seen_with_the_size_of_its_error() {
    // 1 + a x^(-eps), nothing named: the error of the value is a, but one turn changes the
    // vector by 2 pi eps a only.
    let small = Rational::from((1, 100_003));
    let folder = Folder::new("weak");
    let mut log = TurnLog::append(&folder.file("turns")).unwrap();
    for (exponent, seen) in [(-50, true), (-70, false)] {
        let vector = |turn| {
            let part = power((0, 1), -1, 0, &small, turn) << exponent;
            vec![vec![number(1.0) + part]]
        };
        let mut turns = Turns::new(vector(0)).unwrap();
        turns.push(vector(1), -300.0, -200.0, &mut log).unwrap();
        let found = turns.regular_part(&[], std::slice::from_ref(&small), 60, 380);
        assert_eq!(found.is_err(), seen, "2^{exponent}: {found:?}");
    }
}

#[test]
fn a_regular_part_needs_the_turn_that_tests_it() {
    let folder = Folder::new("count");
    let mut log = TurnLog::append(&folder.file("turns")).unwrap();
    let turns = turns(3, &mut log);
    let error = turns
        .regular_part(&all_powers(), &eps(), 60, 380)
        .unwrap_err();
    assert!(error.to_string().contains("need 4 turns"), "{error}");
    let whole = [SingularPower::new(2, 0)];
    let error = turns.regular_part(&whole, &eps(), 60, 380).unwrap_err();
    assert!(error.to_string().contains("is an integer"), "{error}");
    assert!(turns.regular_part(&[], &eps()[..1], 60, 380).is_err());
}

#[test]
fn a_refused_turn_is_in_the_log_and_not_among_the_vectors() {
    let folder = Folder::new("log");
    let path = folder.file("turns");
    let mut log = TurnLog::append(&path).unwrap();
    let mut turns = turns(1, &mut log);
    for tail in [-199.0, f64::NAN, f64::INFINITY] {
        assert!(turns.push(vector(2), tail, -200.0, &mut log).is_err());
    }
    assert!(turns.push(vector(2), -300.0, f64::NAN, &mut log).is_err());
    let mut bad = vector(2);
    bad[1][0] = Complex::with_val(BITS, (f64::NAN, 0));
    assert!(turns.push(bad, -300.0, -200.0, &mut log).is_err());
    assert_eq!(turns.count(), 1);
    // A second program writes behind the first.
    drop(log);
    let mut log = TurnLog::append(&path).unwrap();
    turns.push(vector(2), -300.0, -200.0, &mut log).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    let lines: Vec<serde_json::Value> = text
        .lines()
        .map(|line| serde_json::from_str(line).unwrap())
        .collect();
    let tails: Vec<_> = lines
        .iter()
        .map(|l| l["tail_log2"].as_str().unwrap())
        .collect();
    assert_eq!(
        tails,
        ["-300", "-199", "NaN", "inf", "-300", "-300", "-300"]
    );
    let accepted: Vec<_> = lines
        .iter()
        .map(|l| l["accepted"].as_bool().unwrap())
        .collect();
    assert_eq!(accepted, [true, false, false, false, false, false, true]);
}

fn identity(folder: &Folder) -> RunIdentity {
    std::fs::write(folder.file("system"), "rows").unwrap();
    let settings = json!({"bits": 140, "way": [[0, -1.25], [0, -0.1]], "start": {"orders": 64}});
    RunIdentity::new(&settings)
        .unwrap()
        .with_file("system", &folder.file("system"))
        .unwrap()
        .with_bytes("equations", b"identity")
        .unwrap()
}

#[test]
fn turns_come_back_from_a_state_file_bit_by_bit() {
    let folder = Folder::new("state");
    let mut log = TurnLog::append(&folder.file("turns")).unwrap();
    let turns = turns(4, &mut log);
    let mut state = StateFile::new(folder.file("state"), identity(&folder));
    assert!(state.load::<Turns>().unwrap().is_none());
    state.save("turns", &turns).unwrap();
    let saved = state.load::<Turns>().unwrap().unwrap();
    assert_eq!((saved.stage.as_str(), &saved.content), ("turns", &turns));
    assert!(state.earlier().is_empty());
    // A state that holds a turn beyond its own limit is refused like the turn itself.
    let mut content = serde_json::to_value(&turns).unwrap();
    content["records"][2]["tail_log2"] = json!("-3");
    state.save("turns", &content).unwrap();
    let error = state.load::<Turns>().unwrap_err();
    assert!(error.to_string().contains("turn 3 is refused"), "{error}");
}

#[test]
fn a_state_of_another_run_is_refused_by_name() {
    let folder = Folder::new("other");
    let here = identity(&folder);
    let path = folder.file("state");
    StateFile::new(&path, here.clone()).save("way", &7).unwrap();
    let load = |identity: &RunIdentity| StateFile::new(&path, identity.clone()).load::<u32>();
    assert_eq!(load(&here).unwrap().unwrap().content, 7);
    let changed = |change: &dyn Fn(&mut RunIdentity)| {
        let mut identity = here.clone();
        change(&mut identity);
        load(&identity).unwrap_err().to_string()
    };
    for (place, change) in [
        (
            "settings/bits: 140 in the file, now 160",
            &(|i: &mut RunIdentity| i.settings["bits"] = json!(160)) as &dyn Fn(&mut RunIdentity),
        ),
        ("settings/start/orders", &|i| {
            i.settings["start"]["orders"] = json!(65)
        }),
        ("settings/way", &|i| {
            i.settings["way"][1][1] = json!(-0.10000000000000002)
        }),
        ("settings/new: not in the file", &|i| {
            i.settings["new"] = json!(null)
        }),
        ("settings/bits: 140, not given now", &|i| {
            i.settings.as_object_mut().unwrap().remove("bits");
        }),
        ("inputs/system", &|i| {
            i.inputs.insert("system".into(), "0".into());
        }),
        ("inputs/equations", &|i| {
            i.inputs.remove("equations");
        }),
        ("program", &|i| i.program = "0".into()),
    ] {
        let error = changed(change);
        assert!(
            error.contains(place) && error.contains("another run"),
            "{place}: {error}"
        );
    }
    // The content of an input counts, not its name or time.
    std::fs::write(folder.file("system"), "Rows").unwrap();
    let error = load(
        &here
            .clone()
            .with_file("other", &folder.file("system"))
            .unwrap(),
    );
    assert!(error.unwrap_err().to_string().contains("inputs/other"));
    assert!(here.clone().with_bytes("system", b"").is_err());
    assert!(here.with_file("none", &folder.file("none")).is_err());
}

#[test]
fn an_accepted_difference_stays_on_record() {
    let folder = Folder::new("accept");
    let (old, path) = (identity(&folder), folder.file("state"));
    StateFile::new(&path, old.clone()).save("way", &7).unwrap();
    let mut new = old.clone();
    new.settings["start"]["orders"] = json!(80);
    // A place with the same beginning is another place.
    let mut state = StateFile::new(&path, new.clone()).accept("settings/sta");
    assert!(state.load::<u32>().is_err());
    let mut state = StateFile::new(&path, new.clone()).accept("settings/start");
    state.load::<u32>().unwrap();
    assert_eq!(state.earlier(), std::slice::from_ref(&old));
    state.save("way", &8).unwrap();
    // Later parts of the run still say it.
    let mut state = StateFile::new(&path, new);
    assert_eq!(state.load::<u32>().unwrap().unwrap().content, 8);
    assert_eq!(state.earlier(), [old]);
}

#[test]
fn every_changed_byte_of_a_state_is_seen() {
    let folder = Folder::new("bytes");
    let path = folder.file("state");
    let mut state = StateFile::new(&path, identity(&folder));
    state.save("way", &"0.123@4").unwrap();
    let good = std::fs::read(&path).unwrap();
    for place in 0..good.len() {
        let mut bad = good.clone();
        bad[place] ^= 1;
        std::fs::write(&path, &bad).unwrap();
        assert!(state.load::<String>().is_err(), "byte {place}");
        std::fs::write(&path, &good[..place]).unwrap();
        assert!(state.load::<String>().is_err(), "{place} bytes");
    }
    std::fs::write(&path, &good).unwrap();
    assert!(state.load::<String>().unwrap().is_some());
}

/// `y0 = x`, `y1 = x^2 + x`, `y2 = 0`: `y0' = y0 / x`, `y1' = 2 y1 / x - y0 / x`, `y2' = y2`.
#[test]
fn start_values_are_put_into_their_equations() {
    let entries = vec![(0, 0), (1, 0), (1, 1), (2, 2)];
    let pattern = BlockPattern::new(3, entries.clone()).unwrap();
    let mut matrix = SampleValues::new(4, 1, BITS).unwrap();
    // At x = 1/8.
    for (entry, value) in [8.0, -8.0, 16.0, 1.0].into_iter().enumerate() {
        matrix.set(entry, 0, &number(value)).unwrap();
    }
    let place = |entry: (u32, u32)| pattern.entries().iter().position(|e| *e == entry).unwrap();
    assert!(
        entries
            .iter()
            .enumerate()
            .all(|(index, &entry)| place(entry) == index)
    );
    let x = Float::with_val(BITS, 0.125);
    let values = vec![vec![number(0.125), number(0.140625), number(0.0)]];
    let slopes = vec![vec![number(1.0), number(1.25), number(0.0)]];
    let go = |values: &[Vec<Complex>], slopes: &[Vec<Complex>], zeros: &[usize]| {
        check_start(&pattern, &matrix, values, slopes, &x, zeros, 100)
    };
    assert_eq!(
        go(&values, &slopes, &[2]).unwrap().rest_log2,
        f64::NEG_INFINITY
    );
    let refused = |result: crate::Result<StartCheck>, why: &str| {
        let error = result.unwrap_err().to_string();
        assert!(error.contains(why), "{error}");
    };
    refused(go(&values, &slopes, &[]), "function 2 in lane 0 is zero");
    // Every value and every derivative changed by 2^-90, and by 2^-110, below the limit.
    for function in 0..2 {
        for of_slope in [false, true] {
            for (exponent, seen) in [(-90, true), (-110, false)] {
                let (mut v, mut s) = (values.clone(), slopes.clone());
                let changed = if of_slope { &mut s } else { &mut v };
                changed[0][function] *=
                    Float::with_val(BITS, 1) + (Float::with_val(BITS, 1) >> -exponent);
                assert_eq!(go(&v, &s, &[2]).is_err(), seen, "{function} {of_slope}");
            }
        }
    }
    let mut lost = values.clone();
    lost[0][1] = number(0.0);
    refused(go(&lost, &slopes, &[2]), "do not solve");
    lost[0][1] = Complex::with_val(BITS, (0, f64::INFINITY));
    refused(go(&lost, &slopes, &[2]), "not finite");
    assert!(matches!(
        go(&values[..0], &slopes, &[]),
        Err(Error::InvalidInput(_))
    ));
    // What the check does not see, as its text says: a common factor.
    let double = |v: &[Vec<Complex>]| {
        vec![
            v[0].iter()
                .map(|z| Complex::with_val(BITS, z * 2u32))
                .collect::<Vec<_>>(),
        ]
    };
    assert!(go(&double(&values), &double(&slopes), &[2]).is_ok());
}
