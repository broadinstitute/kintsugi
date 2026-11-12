//! The frame a junction contig is WRITTEN in (audit 7 C7-062; Mark 2026-10-28: the principled fix).
//!
//! Every output that shows a junction contig's sequence or a position on it shows the contig
//! 5'->3': the 5' gene on the left, reading in its sense direction, wherever the contig's own
//! junction determines that (`ContigGeometry::five_prime`); where it does not, as assembled, and
//! the output says which (`orientation`: `5to3` or `index`). Nothing upstream uses this: assembly,
//! measurement, walls, verdicts and every count work on the contig as assembled, and this frame is
//! applied only when a value is written, so no call can depend on it.
//!
//! The stored contig spells gene A (`pair_key.0`) before gene B. `five_prime == Some(true)` (both
//! runs read in sense) means it is already 5'->3'; `Some(false)` (both antisense) means its
//! reverse complement is, and the written contig is that reverse complement; `None` (not
//! determined, or a contig with no junction) keeps the stored contig. Gene identity is never
//! renamed: `A`/`B` labels and per-gene columns keep naming `pair_key.0`/`pair_key.1`.
//!
//! Each map below is named for the kind of value it maps, and each is its own inverse.

/// How one contig is written: its stored length, whether the written contig is the stored
/// contig's reverse complement, and whether the contig's 5'->3' reading was determined.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct ContigFrame {
    flip: bool,
    len: usize,
    oriented: bool,
}

impl ContigFrame {
    /// The frame of a contig of `len` bases whose junction reads `five_prime`
    /// (`ContigGeometry::five_prime`; `None` for a contig with no junction).
    pub(crate) fn new(five_prime: super::contig_geometry::FivePrime, len: usize) -> Self {
        ContigFrame {
            flip: five_prime == Some(false),
            len,
            oriented: five_prime.is_some(),
        }
    }

    /// The stored frame, for a value that is not a junction contig's.
    pub(crate) fn stored(len: usize) -> Self {
        ContigFrame {
            flip: false,
            len,
            oriented: false,
        }
    }

    /// Whether the written contig is the stored contig's reverse complement.
    pub(crate) fn flipped(&self) -> bool {
        self.flip
    }

    /// The `orientation` disclosure: `5to3` when the contig is written 5'->3', `index` when its
    /// reading was not determined and it is written as stored.
    pub(crate) fn orientation(&self) -> &'static str {
        if self.oriented {
            "5to3"
        } else {
            "index"
        }
    }

    /// Which of the pair's two genes is written on the left, as an index into `(pair_key.0,
    /// pair_key.1)`, when the contig is written 5'->3' (that gene is its 5' gene); `None` for an
    /// `index` contig.
    pub(crate) fn five_prime_gene(&self) -> Option<usize> {
        self.oriented.then_some(usize::from(self.flip))
    }

    /// The contig's bases (or any stretch of them read left to right), as written.
    pub(crate) fn seq(&self, s: &[u8]) -> Vec<u8> {
        if self.flip {
            super::reads::revcomp(s)
        } else {
            s.to_vec()
        }
    }

    /// A base offset (0-based).
    pub(crate) fn base(&self, x: usize) -> usize {
        if self.flip {
            self.len - 1 - x
        } else {
            x
        }
    }

    /// A boundary between bases: `j` = the number of bases left of it (the junction offset).
    pub(crate) fn boundary(&self, j: usize) -> usize {
        if self.flip {
            self.len - j
        } else {
            j
        }
    }

    /// The junction offset as written (the contigs FASTA's `junction=`, the junction TSV's
    /// `junction_offset`): the start of the first k-mer of the written contig's right-hand
    /// gene's block, the rule the stored junction offset `j` follows (the first gene-B k-mer
    /// after gene A's block, `stored_labels` the stored contig's per-k-mer labels).
    pub(crate) fn junction(
        &self,
        stored_labels: &[crate::fusion_assembly::KmerGene],
        j: usize,
    ) -> usize {
        if !self.flip {
            return j;
        }
        // Flipped, the right-hand gene is gene A: its first written k-mer is the mirror of the
        // stored gene-A block's LAST k-mer before the junction. The boundary mirror instead would
        // carry over which side the stored label transition put shared (microhomology) bases on.
        let k = self.len + 1 - stored_labels.len();
        match stored_labels[..j.min(stored_labels.len())]
            .iter()
            .rposition(|&g| g == crate::fusion_assembly::KmerGene::A)
        {
            Some(a_last) => self.kmer_start(a_last, k),
            None => self.boundary(j),
        }
    }

    /// An inclusive base interval `(lo, hi)`.
    pub(crate) fn interval(&self, iv: (usize, usize)) -> (usize, usize) {
        if self.flip {
            (self.base(iv.1), self.base(iv.0))
        } else {
            iv
        }
    }

    /// A half-open extent `[lo, hi)`, which may reach past either end of the contig (a read's
    /// projected extent).
    pub(crate) fn span(&self, sp: (i64, i64)) -> (i64, i64) {
        if self.flip {
            let n = self.len as i64;
            (n - sp.1, n - sp.0)
        } else {
            sp
        }
    }

    /// The start of a `k`-mer window.
    pub(crate) fn kmer_start(&self, p: usize, k: usize) -> usize {
        if self.flip {
            self.len - k - p
        } else {
            p
        }
    }

    /// Where a placed read of `read_len` bases starts (its base 0, read in the contig's
    /// direction) when the stored placement puts it at `off` (may be negative).
    pub(crate) fn read_start(&self, off: i64, read_len: i64) -> i64 {
        self.span((off, off + read_len)).0
    }

    /// A strand relative to the contig (`true` = the contig's own direction).
    pub(crate) fn strand(&self, fwd: bool) -> bool {
        fwd != self.flip
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fusions::reads::revcomp;

    const S: &[u8] = b"ACGTTGCAAGGCTTAC"; // 16 bases

    fn flipped() -> ContigFrame {
        ContigFrame::new(Some(false), S.len())
    }

    #[test]
    fn a_contig_is_flipped_only_when_its_junction_reads_antisense() {
        assert!(flipped().flipped());
        assert_eq!(flipped().orientation(), "5to3");
        assert_eq!(
            flipped().five_prime_gene(),
            Some(1),
            "gene B is written first"
        );
        let sense = ContigFrame::new(Some(true), S.len());
        assert!(!sense.flipped());
        assert_eq!(sense.orientation(), "5to3");
        assert_eq!(sense.five_prime_gene(), Some(0));
        let unknown = ContigFrame::new(None, S.len());
        assert!(!unknown.flipped());
        assert_eq!(unknown.orientation(), "index");
        assert_eq!(unknown.five_prime_gene(), None);
        assert_eq!(ContigFrame::stored(S.len()), unknown);
    }

    #[test]
    fn the_written_contig_is_the_reverse_complement_and_positions_follow_it() {
        let f = flipped();
        let w = f.seq(S);
        assert_eq!(w, revcomp(S));
        // A base keeps its identity (complemented) at its mirrored offset.
        for x in 0..S.len() {
            assert_eq!(w[f.base(x)], revcomp(&S[x..=x])[0]);
        }
        // An inclusive interval spells the reverse complement of the stored stretch.
        for (lo, hi) in [(0, 0), (3, 7), (5, 15), (0, 15)] {
            let (a, b) = f.interval((lo, hi));
            assert_eq!(w[a..=b].to_vec(), revcomp(&S[lo..=hi]));
        }
        // A k-mer window spells the reverse complement of the stored window.
        let k = 5;
        for p in 0..=S.len() - k {
            let q = f.kmer_start(p, k);
            assert_eq!(w[q..q + k].to_vec(), revcomp(&S[p..p + k]));
        }
        // A boundary keeps the bases on each side, swapped.
        for j in 0..=S.len() {
            let b = f.boundary(j);
            assert_eq!(w[..b].to_vec(), revcomp(&S[j..]));
            assert_eq!(w[b..].to_vec(), revcomp(&S[..j]));
        }
        // A half-open extent, inside and past the ends.
        for (lo, hi) in [(0i64, 16i64), (3, 9), (-4, 6), (10, 21)] {
            let (a, b) = f.span((lo, hi));
            assert_eq!((a, b), (16 - hi, 16 - lo));
            assert_eq!(b - a, hi - lo, "same length");
        }
        // A read of 6 bases at 3 covers [3, 9); written, it starts at 16 - 9 = 7.
        assert_eq!(f.read_start(3, 6), 7);
        assert_eq!(f.read_start(-2, 6), 12);
        assert!(!f.strand(true) && f.strand(false));
    }

    /// The written junction offset is one fact about the written contig, whichever gene the
    /// contig was stored with first: a contig with 2 bases of microhomology (gene X's block runs
    /// 2 k-mers further right, gene Y's starts 2 earlier, than at a clean join), stored as
    /// written (X = gene A) and reverse-complemented (X = gene B), gives the same offset. The
    /// boundary mirror alone gave a different one (the stored label transition puts the shared
    /// bases on the stored left gene's side).
    #[test]
    fn the_written_junction_offset_does_not_depend_on_the_stored_order() {
        use crate::fusion_assembly::KmerGene::{Neither as N, A, B};
        let k = 5;
        // Written order: X X X X . . X-labels end at 3, Y-labels start at 6 (k-1-m = 2 gaps).
        let written_x_y = |x, y| vec![x, x, x, x, N, N, y, y, y];
        let len = written_x_y(A, B).len() + k - 1; // 13 bases
                                                   // Stored as written: X = gene A.
        let as_written = ContigFrame::new(Some(true), len);
        assert_eq!(as_written.junction(&written_x_y(A, B), 6), 6);
        // Stored reverse-complemented: the labels reversed, X = gene B; the stored junction is the
        // first B (= X) k-mer after the A (= Y) block.
        let mut stored: Vec<_> = written_x_y(B, A);
        stored.reverse(); // [A, A, A, N, N, B, B, B, B]
        let j_stored = 5;
        assert_eq!(stored[j_stored], B);
        let flipped = ContigFrame::new(Some(false), len);
        assert_eq!(
            flipped.junction(&stored, j_stored),
            6,
            "the same written offset"
        );
        assert_ne!(
            flipped.boundary(j_stored),
            6,
            "the mirror alone differs here"
        );
        // At a clean join (k-1 unlabelled windows between the blocks) it is the boundary mirror.
        let clean = vec![A, A, A, N, N, N, N, B, B];
        let len = clean.len() + k - 1;
        let f = ContigFrame::new(Some(false), len);
        assert_eq!(f.junction(&clean, 7), f.boundary(7));
    }

    #[test]
    fn every_map_is_its_own_inverse_and_the_identity_unflipped() {
        for f in [flipped(), ContigFrame::new(Some(true), S.len())] {
            assert_eq!(f.seq(&f.seq(S)), S);
            for x in 0..S.len() {
                assert_eq!(f.base(f.base(x)), x);
            }
            for j in 0..=S.len() {
                assert_eq!(f.boundary(f.boundary(j)), j);
            }
            assert_eq!(f.interval(f.interval((2, 9))), (2, 9));
            assert_eq!(f.span(f.span((-3, 20))), (-3, 20));
            assert_eq!(f.kmer_start(f.kmer_start(4, 5), 5), 4);
            assert_eq!(f.read_start(f.read_start(-2, 7), 7), -2);
            assert!(f.strand(f.strand(true)));
        }
        let id = ContigFrame::new(Some(true), S.len());
        assert_eq!(id.seq(S), S);
        assert_eq!(
            (id.base(3), id.boundary(4), id.interval((2, 5))),
            (3, 4, (2, 5))
        );
        assert_eq!(
            (id.span((1, 4)), id.kmer_start(2, 5), id.read_start(3, 6)),
            ((1, 4), 2, 3)
        );
    }
}
