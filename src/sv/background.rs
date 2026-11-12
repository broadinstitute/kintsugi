//! The per-sample background floor for deletions, deletion-insertions and duplications.
//!
//! Every full BAM carries a background of small structural junctions at a low fraction of the
//! local molecules (library artefacts such as template switching, and error-driven delins). A
//! genuine event is germline (near 0.5 or 1.0 of the molecules in a diploid genome) or somatic at
//! the tumour's clonal fraction. The sample itself says where its background ends; no other
//! sample is consulted.
//!
//! Per class (DEL, COMPLEX, DUP; INS is not floored), over the events that pass every other gate:
//! 1. AF NA → `af_na`: an event that cannot be measured cannot be told from the background.
//! 2. Background = events with AF below [`GERMLINE_HALF`], half the heterozygous fraction, which a
//!    diploid germline event does not reach except by noise.
//! 3. With the background AF modelled as exponential, the floor is the AF above which fewer than
//!    [`EXPECTED_BACKGROUND`] background events are expected: `mean * ln(n / EXPECTED_BACKGROUND)`.
//!    An event's floor is computed WITHOUT that event: a real event below [`GERMLINE_HALF`] is
//!    otherwise part of the background it is compared with, and in a sample with little background
//!    it raises its own floor over itself. (The mean, not the median: the background is heavier-
//!    tailed than an exponential, so a floor from its centre sits well below the tail it must
//!    clear.) 0 when the background without the event is empty.
//! 4. AF below the event's floor → `below_background`.
//!
//! A PASS event with a measured AF below [`GERMLINE_HALF`] is labelled `low_af` ([`af_flag`]):
//! somatic, subclonal or a recurrent artefact, labelled rather than hidden. One floor per class,
//! not per size. Evidence BAMs deplete reference molecules, so AF and the floor there mean little.

use std::collections::HashMap;

use super::af::AlleleFraction;
use super::annotate::Kind;
use super::events::Event;

/// Half the heterozygous germline allele fraction.
pub(crate) const GERMLINE_HALF: f64 = 0.25;
/// Background events per sample and class expected above the floor.
pub(crate) const EXPECTED_BACKGROUND: f64 = 0.1;

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct Floor {
    /// Background events (measured AF below [`GERMLINE_HALF`]) in the class.
    pub n_bg: usize,
    /// Their mean AF (0 when there are none).
    pub m_bg: f64,
    /// Their AF sum, from which each event's own floor leaves it out.
    pub s_bg: f64,
    /// The floor of an event that is not itself background (AF at or above [`GERMLINE_HALF`]).
    pub floor: f64,
}

/// `mean * ln(n / EXPECTED_BACKGROUND)` of a background of `n` events summing to `sum`.
fn floor_from(n: usize, sum: f64) -> f64 {
    if n == 0 {
        return 0.0;
    }
    ((sum.max(0.0) / n as f64) * (n as f64 / EXPECTED_BACKGROUND).ln()).max(0.0)
}

/// The class's background from the allele fractions of its candidate events.
pub(crate) fn floor_of(afs: &[f64]) -> Floor {
    let bg: Vec<f64> = afs.iter().copied().filter(|&x| x < GERMLINE_HALF).collect();
    if bg.is_empty() {
        return Floor::default();
    }
    let n_bg = bg.len();
    let s_bg: f64 = bg.iter().sum();
    Floor {
        n_bg,
        m_bg: s_bg / n_bg as f64,
        s_bg,
        floor: floor_from(n_bg, s_bg),
    }
}

impl Floor {
    /// The floor an event of allele fraction `x` is compared with: the background without it.
    pub(crate) fn for_event(&self, x: f64) -> f64 {
        if x < GERMLINE_HALF && self.n_bg > 0 {
            floor_from(self.n_bg - 1, self.s_bg - x)
        } else {
            self.floor
        }
    }
}

/// `low_af` for a called event with a measured AF below [`GERMLINE_HALF`], else empty.
pub(crate) fn af_flag(call: &str, af: Option<f64>) -> &'static str {
    match af {
        Some(x) if call == "PASS" && x < GERMLINE_HALF => "low_af",
        _ => "",
    }
}

/// The floored classes.
pub(crate) const FLOORED: [Kind; 3] = [Kind::Del, Kind::Complex, Kind::Dup];

/// Apply the floor to the candidates (`call == "PASS"`) of every floored class. Returns each
/// class's background and each measured candidate's own floor.
pub(crate) fn apply(
    events: &mut [Event],
    afs: &HashMap<usize, AlleleFraction>,
) -> (HashMap<Kind, Floor>, HashMap<usize, f64>) {
    let mut floors = HashMap::new();
    let mut own = HashMap::new();
    for kind in FLOORED {
        let cand: Vec<usize> = (0..events.len())
            .filter(|&i| events[i].kind == kind && events[i].call == "PASS")
            .collect();
        let measured: Vec<f64> = cand
            .iter()
            .filter_map(|i| afs.get(i).and_then(|a| a.af))
            .collect();
        let f = floor_of(&measured);
        for &i in &cand {
            events[i].call = match afs.get(&i).and_then(|a| a.af) {
                None => "af_na",
                Some(x) => {
                    let fl = f.for_event(x);
                    own.insert(i, fl);
                    if x < fl {
                        "below_background"
                    } else {
                        "PASS"
                    }
                }
            };
            if events[i].call != "PASS" {
                events[i].tier = "";
            }
        }
        floors.insert(kind, f);
    }
    (floors, own)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn no_background_means_no_floor() {
        assert_eq!(floor_of(&[0.5, 0.95]), Floor::default());
    }

    #[test]
    fn the_floor_is_where_a_tenth_of_a_background_event_is_expected() {
        // 100 background events of mean 0.01: floor = 0.01 * ln(1000) = 0.069
        let mut v = vec![0.01; 100];
        v.push(0.5);
        let f = floor_of(&v);
        assert_eq!(f.n_bg, 100);
        assert!((f.floor - 0.01 * 1000f64.ln()).abs() < 1e-9);
        assert!(0.5 > f.floor);
    }

    #[test]
    fn a_real_event_does_not_raise_its_own_floor() {
        // One subclonal event among a thin background: with itself in the mean its floor would
        // be (0.165 / 3) * ln(30) = 0.187 and it would hide; without itself it is
        // 0.0075 * ln(20) = 0.022.
        let f = floor_of(&[0.005, 0.01, 0.15]);
        let with_itself = f.m_bg * (3.0f64 / EXPECTED_BACKGROUND).ln();
        assert!(with_itself > 0.15);
        let own = f.for_event(0.15);
        assert!((own - 0.0075 * 20f64.ln()).abs() < 1e-9);
        assert!(0.15 >= own);
        assert_eq!(af_flag("PASS", Some(0.15)), "low_af");
        // A background event is still judged against the others, the real one included.
        assert!(f.for_event(0.005) > 0.005);
        // An event above half the heterozygous fraction is not background: the whole set's floor.
        assert_eq!(f.for_event(0.5), f.floor);
        assert_eq!(af_flag("PASS", Some(0.5)), "");
        assert_eq!(af_flag("below_background", Some(0.01)), "");
    }

    #[test]
    fn a_lone_background_event_has_no_floor() {
        let f = floor_of(&[0.002]);
        assert_eq!(f.for_event(0.002), 0.0);
    }
}
