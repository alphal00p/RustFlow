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
        turns.push(vector(turn), -390.0, -380.0, log).unwrap();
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
        turns.push(vector(1), -390.0, -380.0, &mut log).unwrap();
        let found = turns.regular_part(&[], std::slice::from_ref(&small), 60, 380);
        assert_eq!(found.is_err(), seen, "2^{exponent}: {found:?}");
    }
}

/// The turns of `vector`, as many as `count`.
fn turned(count: u32, log: &mut TurnLog, vector: impl Fn(u32) -> Vec<Complex>) -> Turns {
    let mut turns = Turns::new(vec![vector(0)]).unwrap();
    for turn in 1..=count {
        turns.push(vec![vector(turn)], -390.0, -380.0, log).unwrap();
    }
    turns
}

#[test]
fn turns_that_change_nothing_give_no_value() {
    // 3 + 7 x^(-eps) on a circle that misses zero, or with a turn that was not made.
    let folder = Folder::new("still");
    let mut log = TurnLog::append(&folder.file("turns")).unwrap();
    let eps = Rational::from((1, 601));
    let named = [SingularPower::new(0, -1)];
    let part = |turns: &Turns, powers: &[SingularPower]| {
        turns.regular_part(powers, std::slice::from_ref(&eps), 60, 380)
    };
    let function = |turn| number(3.0) + power((0, 1), -1, 0, &eps, turn) * 7u32;
    // Not even one: a second function does not change, and rounding is no change.
    let vector = |turn: u32, rounding: u32| {
        let error = Float::with_val(BITS, rounding) >> 390;
        vec![function(turn) + error, number(5.0)]
    };
    for made in [[0, 0, 0], [0, 1, 1], [0, 0, 1]] {
        let turns = turned(2, &mut log, |turn| vector(made[turn as usize], turn));
        let error = part(&turns, &named).unwrap_err().to_string();
        assert!(error.contains("changes no function"), "{made:?}: {error}");
        assert!(error.contains("x^(0 + -1 eps) is named"), "{error}");
    }
    let good = turned(2, &mut log, |turn| vector(turn, turn));
    let found = part(&good, &named).unwrap();
    for (found, value) in found[0].iter().zip([3u32, 5]) {
        let Regular::Value(found) = found else {
            panic!("{found:?}")
        };
        assert!(size(&Complex::with_val(BITS, found - value)) < -300.0);
    }
    // Without a named power it is what a regular vector does; the text says so.
    let regular = turned(1, &mut log, |_| vector(0, 0));
    assert!(matches!(
        part(&regular, &[]).unwrap()[0][0],
        Regular::Value(_)
    ));
}

#[test]
fn more_good_bits_than_the_tails_allow_are_refused() {
    // 3 + 7 x^(-eps) with turns that were not made; the vectors differ by errors of 2^-100.
    let folder = Folder::new("claim");
    let mut log = TurnLog::append(&folder.file("turns")).unwrap();
    let eps = Rational::from((1, 601));
    let named = [SingularPower::new(0, -1)];
    let start = number(3.0) + power((0, 1), -1, 0, &eps, 0) * 7u32;
    let vector = |turn: u32| {
        let error = Float::with_val(BITS, turn * turn) >> 100;
        vec![vec![start.clone() + error]]
    };
    let mut turns = Turns::new(vector(0)).unwrap();
    // The worst tail counts, wherever it is.
    for (turn, tail) in [(1, -100.5), (2, -300.0)] {
        turns.push(vector(turn), tail, -90.0, &mut log).unwrap();
    }
    let part = |bits| turns.regular_part(&named, std::slice::from_ref(&eps), 60, bits);
    for claimed in [380, 101] {
        let error = part(claimed).unwrap_err().to_string();
        assert!(error.contains("turn 1 has a tail of 2^-100.5"), "{error}");
    }
    let error = part(90).unwrap_err().to_string();
    assert!(error.contains("changes no function"), "{error}");
    assert!(error.contains("then do not name it"), "{error}");
}

#[test]
fn a_function_that_is_zero_everywhere_has_no_value() {
    let folder = Folder::new("zero");
    let mut log = TurnLog::append(&folder.file("turns")).unwrap();
    let eps = Rational::from((1, 601));
    let turns = turned(1, &mut log, |_| vec![number(0.0), number(5.0)]);
    let found = turns.regular_part(&[], &[eps], 60, 380).unwrap();
    let nothing = f64::NEG_INFINITY;
    assert_eq!(
        found[0][0],
        Regular::BelowNoise {
            below_log2: nothing
        }
    );
    assert_eq!(found[0][1], Regular::Value(number(5.0)));
}

#[test]
fn every_pair_of_sets_of_turns_has_to_agree() {
    // One of the three vectors is wrong, so one pair agrees and the other does not.
    let folder = Folder::new("pairs");
    let mut log = TurnLog::append(&folder.file("turns")).unwrap();
    let eps = Rational::from((1, 601));
    for wrong in [0, 2] {
        let turns = turned(2, &mut log, |turn| {
            let error = Float::with_val(BITS, u32::from(turn == wrong)) >> 30;
            vec![number(3.0) + error]
        });
        let found = turns.regular_part(&[], std::slice::from_ref(&eps), 60, 380);
        assert!(found.is_err(), "{wrong}: {found:?}");
    }
}

#[test]
fn a_vector_with_other_functions_or_lanes_is_refused() {
    let folder = Folder::new("shape");
    let mut log = TurnLog::append(&folder.file("turns")).unwrap();
    let lanes = |sizes: &[usize]| -> Vec<Vec<Complex>> {
        sizes.iter().map(|&size| vec![number(1.0); size]).collect()
    };
    assert!(Turns::new(lanes(&[2, 1])).is_err());
    let mut turns = Turns::new(lanes(&[2, 2])).unwrap();
    for other in [&[2, 1][..], &[2, 3], &[3, 3], &[2], &[2, 2, 2]] {
        let error = turns.push(lanes(other), -390.0, -380.0, &mut log);
        let error = error.unwrap_err().to_string();
        assert!(error.contains("other lanes or functions"), "{error}");
    }
    assert_eq!(turns.count(), 0);
}

#[test]
fn several_missing_powers_that_cancel_need_a_margin() {
    // 1 + 2^k f with f = w, 2 w - w^2 or 3 w - 3 w^2 + w^3 for w = x^-eps: f is 1 at the start,
    // and one turn changes it by (2 pi eps)^m for m powers.
    let folder = Folder::new("several");
    // The largest error that is let through with 60 bits asked for, as the text gives it.
    for (eps, worst) in [
        (Rational::from((1, 601)), [-60.0, -53.4, -46.8]),
        (Rational::from((1, 1_000_000_000)), [-60.0, -32.8, -5.5]),
    ] {
        for (missing, worst) in worst.into_iter().enumerate() {
            let error_of = |exponent: i32, bits: u32| {
                let vector = |turn| {
                    // log x = 2 pi i turn: every power is 1 before the first turn.
                    let angle = Float::with_val(BITS, Constant::Pi) * 2u32 * turn;
                    let angle: Float = angle * Float::with_val(BITS, &eps);
                    let factor = Complex::with_val(BITS, (0, -angle)).exp();
                    // Coefficients of size 1 with vanishing moments up to missing - 1.
                    let all: &[i32] = [&[1][..], &[2, -1], &[3, -3, 1]][missing];
                    let mut sum = Complex::new(BITS);
                    let mut now = Complex::with_val(BITS, 1);
                    for coefficient in all {
                        now *= &factor;
                        sum += Complex::with_val(BITS, &now * *coefficient);
                    }
                    vec![number(1.0) + (sum << exponent)]
                };
                let turns = turned(
                    1,
                    &mut TurnLog::append(&folder.file("turns")).unwrap(),
                    vector,
                );
                let found = turns.regular_part(&[], std::slice::from_ref(&eps), bits, 380);
                found.ok().map(|found| match &found[0][0] {
                    Regular::Value(value) => size(&Complex::with_val(BITS, value - 1u32)),
                    other => panic!("{other:?}"),
                })
            };
            let through = |bits| {
                let all = (-90..0).filter_map(|exponent| error_of(exponent, bits));
                all.fold(f64::NEG_INFINITY, f64::max)
            };
            let found = through(60);
            assert!(
                (found - worst).abs() <= 2.0,
                "{missing}: {found}, text {worst}"
            );
            // With the margin that the text asks for the error is what was asked for.
            let each = (std::f64::consts::TAU * eps.to_f64()).recip().log2().ceil() as u32;
            assert!(through(60 + each * missing as u32) <= -58.0);
        }
    }
}

#[test]
fn a_function_near_the_noise_does_not_hold_back_the_others() {
    let folder = Folder::new("near");
    let mut log = TurnLog::append(&folder.file("turns")).unwrap();
    let eps = Rational::from((1, 601));
    let vector = |turn| {
        let singular = power((0, 1), -1, 0, &eps, turn);
        vec![
            number(3.0) + &singular,
            (number(1.0) >> 120) + &singular,
            singular,
        ]
    };
    let turns = turned(2, &mut log, vector);
    let named = [SingularPower::new(0, -1)];
    let found = turns
        .regular_part(&named, std::slice::from_ref(&eps), 200, 300)
        .unwrap();
    assert!(matches!(found[0][0], Regular::Value(_)));
    assert!(matches!(found[0][1], Regular::NearNoise { noise_log2 } if noise_log2 < -280.0));
    assert!(matches!(found[0][2], Regular::BelowNoise { .. }));
}

#[test]
fn the_noise_contains_what_the_singular_parts_leave() {
    // A pure x^(-2 eps) with an error of 2^-200 in one vector: dividing by 1 - w makes it
    // 2^5.6 times larger. It is noise, not a sign of a missing power.
    let folder = Folder::new("growth");
    let mut log = TurnLog::append(&folder.file("turns")).unwrap();
    let eps = Rational::from((1, 601));
    let vector = |turn| {
        let error = Float::with_val(BITS, u32::from(turn == 1)) >> 200;
        vec![power((0, 1), -2, 0, &eps, turn) * (error + 1u32)]
    };
    let turns = turned(2, &mut log, vector);
    let named = [SingularPower::new(0, -2)];
    let found = turns.regular_part(&named, std::slice::from_ref(&eps), 60, 200);
    let found = found.unwrap();
    assert!(
        matches!(found[0][0], Regular::BelowNoise { below_log2 } if below_log2 < -180.0),
        "{found:?}"
    );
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
    for limit in [f64::NAN, f64::INFINITY] {
        let error = turns.push(vector(2), -300.0, limit, &mut log).unwrap_err();
        assert!(error.to_string().contains("has to be finite"), "{error}");
    }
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
        ["-390", "-199", "NaN", "inf", "-300", "-300", "-300", "-300"]
    );
    let accepted: Vec<_> = lines
        .iter()
        .map(|l| l["accepted"].as_bool().unwrap())
        .collect();
    assert_eq!(
        accepted,
        [true, false, false, false, false, false, false, true]
    );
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
fn both_parts_of_a_number_keep_their_precision() {
    let folder = Folder::new("precision");
    let mut log = TurnLog::append(&folder.file("turns")).unwrap();
    let third = |bits| Float::with_val(bits, 1) / 3u32;
    let vector = |_| {
        vec![
            Complex::from((third(53), third(400))),
            Complex::from((third(400), Float::with_val(1, 1))),
        ]
    };
    let turns = turned(1, &mut log, vector);
    let mut state = StateFile::new(folder.file("state"), identity(&folder));
    state.save("turns", &turns).unwrap();
    let saved = state.load::<Turns>().unwrap().unwrap().content;
    assert_eq!(saved, turns);
    // Equal numbers can have different precision: compare what is written, too.
    let [saved, turns] = [saved, turns].map(|turns| serde_json::to_value(turns).unwrap());
    assert_eq!(saved, turns);
    let bits = |function: usize, part: usize| &saved["vectors"][1][0][function][part][0];
    assert_eq!(
        [bits(0, 0), bits(0, 1), bits(1, 0), bits(1, 1)],
        [53, 400, 400, 1]
    );
}

#[test]
fn what_would_not_come_back_is_not_written() {
    let folder = Folder::new("nan");
    let mut state = StateFile::new(folder.file("state"), identity(&folder));
    state.save("way", &vec![Some(0.1)]).unwrap();
    for bad in [f64::NAN, f64::INFINITY] {
        let error = state.save("way", &vec![Some(bad)]).unwrap_err();
        assert!(error.to_string().contains("nothing was written"), "{error}");
        assert!(state.save("way", &vec![bad]).is_err());
    }
    let good = state.load::<Vec<Option<f64>>>().unwrap().unwrap();
    assert_eq!(good.content, [Some(0.1)]);
    // Settings: a large integer would be rounded, and two runs would look the same.
    for bits in [1u128 << 100, (1 << 100) + 1] {
        let error = RunIdentity::new(&std::collections::BTreeMap::from([("bits", bits)]));
        assert!(error.unwrap_err().to_string().contains("settings of a run"));
    }
    assert!(RunIdentity::new(&json!({"a": u64::MAX, "b": i64::MIN, "c": 0.1})).is_ok());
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
fn a_digest_is_that_of_the_whole_file_and_of_this_program() {
    let folder = Folder::new("digest");
    let long: Vec<u8> = (0..200_000u32).map(|i| (i % 251) as u8).collect();
    std::fs::write(folder.file("long"), &long).unwrap();
    let identity = RunIdentity::new(&json!({}))
        .unwrap()
        .with_file("file", &folder.file("long"))
        .unwrap()
        .with_bytes("bytes", &long)
        .unwrap()
        .with_file("program", &std::env::current_exe().unwrap())
        .unwrap();
    assert_eq!(identity.inputs["file"], identity.inputs["bytes"]);
    assert_eq!(identity.program, identity.inputs["program"]);
}

#[test]
fn a_state_that_cannot_be_read_or_replaced_is_an_error() {
    let folder = Folder::new("unreadable");
    // A folder in the place of the file: this is not "no state".
    std::fs::create_dir(folder.file("folder")).unwrap();
    let mut state = StateFile::new(folder.file("folder"), identity(&folder));
    let error = state.load::<u32>().unwrap_err().to_string();
    assert!(error.contains("cannot be read"), "{error}");
    // A new state is written beside the old one, which stays if that fails.
    let mut state = StateFile::new(folder.file("state"), identity(&folder));
    state.save("way", &7).unwrap();
    std::fs::create_dir(folder.file("state.new")).unwrap();
    assert!(state.save("way", &8).is_err());
    assert_eq!(state.load::<u32>().unwrap().unwrap().content, 7);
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
    state.save("way", &"0.123@4".to_string()).unwrap();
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

/// One equation `y' = a y` for every function: value, derivative and coefficient of each.
fn alone(functions: &[(Complex, Complex, Complex)], scale: Float) -> crate::Result<StartCheck> {
    let count = functions.len();
    let pattern = BlockPattern::new(count, (0..count as u32).map(|f| (f, f)).collect()).unwrap();
    let mut matrix = SampleValues::new(count, 1, BITS).unwrap();
    for (entry, (_, _, coefficient)) in functions.iter().enumerate() {
        matrix.set(entry, 0, coefficient).unwrap();
    }
    let values = vec![functions.iter().map(|f| f.0.clone()).collect()];
    let slopes = vec![functions.iter().map(|f| f.1.clone()).collect()];
    check_start(&pattern, &matrix, &values, &slopes, &scale, &[], 100)
}

fn two_to(exponent: i32) -> Complex {
    number(1.0) << exponent
}

#[test]
fn the_rest_is_measured_against_its_own_function() {
    let one = Float::with_val(BITS, 1);
    // The second function is wrong by 2^-90 of its size, beside one that is 2^120.
    let large = (two_to(120), two_to(120), two_to(0));
    let small = |error: i32| (two_to(0), two_to(0) + two_to(error), two_to(0));
    let error = alone(&[large.clone(), small(-90)], one.clone()).unwrap_err();
    assert!(
        error.to_string().contains("function 1 in lane 0"),
        "{error}"
    );
    let good = alone(&[large, small(-110)], one).unwrap();
    assert_eq!((good.rest_log2, good.at), (-110.0, (1, 0)));
}

#[test]
fn the_scale_is_the_length_on_which_the_functions_change() {
    let scale = || Float::with_val(BITS, 1) >> 40;
    // A function next to its zero: the size is that of scale y' = 2^-40, not of y = 2^-60 and
    // not of y' = 1. The rest of 2^-90 is 2^-90 of it.
    let small = (two_to(-60), two_to(0) + two_to(-90), two_to(60));
    let error = alone(std::slice::from_ref(&small), scale()).unwrap_err();
    assert!(error.to_string().contains("leaves 2^-90.0"), "{error}");
    // A large function: a rest of 2^-70 changes it by 2^-110 only on this length.
    let large = (two_to(0), two_to(10) + two_to(-70), two_to(10));
    let good = alone(std::slice::from_ref(&large), scale()).unwrap();
    assert!((good.rest_log2 + 110.0).abs() < 1e-9, "{good:?}");
}

#[test]
fn the_scale_has_to_be_a_length() {
    let good = (two_to(0), two_to(0), two_to(0));
    for scale in [0.0, -1.0, f64::INFINITY, f64::NAN] {
        let scale = Float::with_val(BITS, scale);
        let error = alone(std::slice::from_ref(&good), scale).unwrap_err();
        assert!(error.to_string().contains("positive and finite"), "{error}");
    }
}

#[test]
fn every_lane_has_its_own_matrix() {
    // y' = y in the first lane and y' = 3 y in the second.
    let pattern = BlockPattern::new(1, vec![(0, 0)]).unwrap();
    let one = Float::with_val(BITS, 1);
    let mut matrix = SampleValues::new(1, 2, BITS).unwrap();
    matrix.set(0, 0, &number(1.0)).unwrap();
    matrix.set(0, 1, &number(3.0)).unwrap();
    let go = |slope: f64| {
        let values = vec![vec![number(1.0)], vec![number(1.0)]];
        let slopes = vec![vec![number(1.0)], vec![number(slope)]];
        check_start(&pattern, &matrix, &values, &slopes, &one, &[], 100)
    };
    assert!(go(3.0).is_ok());
    let error = go(1.0).unwrap_err().to_string();
    assert!(error.contains("function 0 in lane 1"), "{error}");
}

#[test]
fn a_function_that_is_named_zero_has_to_solve_its_equation() {
    // y0' = y0 and y1' = y0: y1 = 0 with y1' = 0 is no solution.
    let pattern = BlockPattern::new(2, vec![(0, 0), (1, 0)]).unwrap();
    let one = Float::with_val(BITS, 1);
    let mut matrix = SampleValues::new(2, 1, BITS).unwrap();
    matrix.set(0, 0, &number(1.0)).unwrap();
    matrix.set(1, 0, &number(1.0)).unwrap();
    let values = vec![vec![number(1.0), number(0.0)]];
    let error = check_start(&pattern, &matrix, &values, &values, &one, &[1], 100);
    let error = error.unwrap_err().to_string();
    assert!(error.contains("function 1 in lane 0 is zero"), "{error}");
}

#[test]
fn a_matrix_that_is_not_complete_is_refused() {
    let pattern = BlockPattern::new(1, vec![(0, 0)]).unwrap();
    let one = Float::with_val(BITS, 1);
    // y' = 0 with a constant: good only because an entry was forgotten.
    let go = |matrix: &SampleValues, lanes: usize, bits: u32| {
        let (value, slope) = (
            vec![vec![number(1.0)]; lanes],
            vec![vec![number(0.0)]; lanes],
        );
        check_start(&pattern, matrix, &value, &slope, &one, &[], bits)
    };
    let new = |entries, lanes, bits| SampleValues::new(entries, lanes, bits).unwrap();
    let error = go(&new(1, 1, BITS), 1, 100).unwrap_err().to_string();
    assert!(error.contains("did not set entry 0"), "{error}");
    for (entries, lanes) in [(2, 1), (1, 1), (1, 3)] {
        let mut matrix = new(entries, lanes, BITS);
        matrix.set_zero();
        let error = go(&matrix, 2, 100).unwrap_err().to_string();
        assert!(error.contains("the supplier gave"), "{error}");
    }
    let mut matrix = new(1, 1, 128);
    matrix.set_zero();
    assert!(go(&matrix, 1, 300).is_err());
    assert!(go(&matrix, 1, 100).is_ok());
}
