//! Conditioning by panel size (lcWGS): which panel haplotypes each sample copies
//! from, and how many Gibbs chains average them.
//!
//! Each sample's conditioning set is the union of its PBWT rank layers over the chunk,
//! capped at `kpbwt`. On the panels measured the union exceeds the cap, so the order
//! that caps it decides the set.
//!
//! **A biobank-size panel** (>= [`BIG_PANEL_MIN_HAPS`] haplotypes) keeps the 2,000
//! members harvested most often ([`CapOrder::Score`]; ties by a priority keyed
//! by the panel's sample IDs, `faithful_select::hap_priority`), without the
//! rare-carrier augmentation, in two Gibbs chains of 20 iterations (15 main; seeds 1000
//! apart, dosages averaged), at every coverage. The previous default took the
//! first `round(0.066 n_ref)` (4,986 of 75,552) in GLIMPSE2's rank order, emitted by
//! index, and above 3,000 `LCWGS_KMAX` then kept the lowest indices: what was left depended on the order the panel lists its samples
//! in (Han Chinese HG005-HG007 96.7% non-reference concordance on one panel, 97.8%
//! on the same panel reversed) and no rare carrier fitted. The cap by count reads no
//! index (except to break ties on a panel without one distinct ID per sample), so a
//! panel in another order gives the same result up to seed noise (three seeds: 98.51 and
//! 98.48% over HG003-HG006), not the same bits: the PBWT itself starts in panel order.
//! `LCWGS_CHRWIDE_PBWT` selects once, before there is anything to count, and is
//! not capped by it.
//!
//! Measured on a 75,552-haplotype panel (chr22, true reads, SNP non-reference
//! concordance): HG002-HG004 at 0.6 / 1.3 / 2.3 / 4x 99.21 / 99.31 / 99.41 / 99.50%
//! (previous default 99.09 / 99.19 / 99.36 / 99.44, GLIMPSE2 98.99 / 99.07 / 99.26
//! / 99.30), HG005-HG007 96.43 / 97.70 / 98.45 / 98.90% (94.81 / 96.70 / 97.61 / 98.31;
//! 96.03 / 97.41 / 98.15 / 98.64). Twenty 1000 Genomes samples the design was not chosen
//! on, on the panel without 1000 Genomes, against GLIMPSE2 on the same panel (mean
//! difference, SE over samples): 1x +0.054 pp (0.024), dosage R2 +0.0006 (19 of 20
//! samples); 4x +0.015 (0.015), R2 +0.0008 (20 of 20), a sixth fewer false non-reference
//! calls; at 4x and panel MAF 0.1-5% it makes fewer non-reference calls, wrong ones and
//! right ones (0.1-0.5% -0.62 pp concordance, false calls 3.5 against 5.2%, R2 +0.005).
//! chr20, five of the GIAB samples at 1.3x and 4x: above GLIMPSE2 in 10 of 10 runs, SNPs
//! and indels. Half the CPU of the previous default at 1x, 16% less at 4x.
//!
//! `LCWGS_BIG_PANEL=rank` restores that previous default (2.0.0-rc8, same output): the
//! rank order at the adaptive depth (`LCWGS_KPBWT`, else `round(0.066 n_ref)`), the
//! augmentation, one chain of 30 iterations and, at soft likelihoods and a depth above
//! 3,000 (45,463 haplotypes by the adaptive rule), a SPLIT deep pass of its own
//! ([`BIG_PANEL_SPLIT`]: depth 2000, `k_max` 3000) for the sites of panel MAF 0.5-10%.
//! `order` is `rank` with the older SPLIT (5-10%, `k_max` 5000, the run's depth); `0` the
//! index order with that SPLIT, on every panel. An explicit `LCWGS_QUAL_TRUNC` (`score`
//! included) or a supplied cap plan replaces the order of `rank`, `order` or `0`, and
//! alone is `rank` with that order: only when both knobs are unset is the default taken
//! as a whole. `LCWGS_KPBWT`, `LCWGS_N_ITER`, `LCWGS_N_MAIN` and `LCWGS_GIBBS_RESTARTS`
//! each override their part.
//!
//! **A smaller panel** (1000 Genomes size) takes the small-panel profile when its
//! likelihoods are soft (the coverage gate of the SPLIT: mean
//! normalised GL peakedness below `LCWGS_SPLIT_GL_THR`, 0.84; true 2x reads 0.73, 4x
//! 0.88-0.89) (`LcwgsParams::two_chains`): the rank-order
//! cap at depth 2000, no rare-carrier augmentation, and two Gibbs chains of 20
//! iterations (15 main; seeds 1000 apart, dosages averaged) in place of one of 30
//! (25 main). The index order's base there is the first 1,000 samples of the panel
//! (on the 6,332-haplotype panel no TSI, GBR, FIN, CDX, GIH or LWK haplotype), and
//! the augmentation, which adds a rare site's panel carriers to a haplotype that
//! sampled its minor allele, was what reached carriers outside it; keyed on the
//! sampled allele it feeds back on itself and leaves a chain's dose all-or-nothing
//! (confident false calls and confident misses). With the rank order it is not
//! needed, and the second chain takes the chain-to-chain variance that is a large
//! part of the 0.5x loss. Measured at true 0.5-2x (chr22, HG002-HG004 at 20-30 and
//! 35-45 Mb, HG005-HG007 at 20-30 Mb, 6,332-haplotype panel, three seeds, paired;
//! 1-Mb block bootstrap): per-sample R² +0.00057 [+0.00034, +0.00081] (65 of 81
//! sample-seed pairs), panel MAF < 0.5% +0.0052 [+0.0027, +0.0081] (26 of 27),
//! 0.5-1% +0.0050 [+0.0027, +0.0074]; ~2.3x (4,478-haplotype panel, six GIAB
//! genomes) non-reference-truth R² +0.00054 (13 of 18), every MAF bin up; six capture
//! libraries (chr22, three seeds) non-reference concordance +0.018 pp (11 of 18),
//! heterozygote precision +0.129 (18 of 18), MAF < 0.5% -0.205 (5 of 18: fewer rare
//! non-reference calls, wrong ones as well as right ones); CPU about a fifth lower.
//! Confident likelihoods keep the previous conditioning (index order, the
//! augmentation, one chain of 30), which measured better there: HG002 likelihood (`PL`)
//! files at 4x and 10x lost 0.00010 and 0.00003 R² with the profile (10 and 12 more
//! genotype errors, lower in each of three seeds; 30x level), and at true 4x it gained
//! 0.00031 on one held-out set and 0.00002-0.00003 on the other two (with 2-10% MAF bins
//! lower on one). `LCWGS_SMALL_PANEL=old`, an explicit `LCWGS_QUAL_TRUNC` (or a supplied
//! cap plan) and `LCWGS_BIG_PANEL=0` keep the previous conditioning at any coverage;
//! `LCWGS_N_ITER`, `LCWGS_N_MAIN` and `LCWGS_GIBBS_RESTARTS` override their part.

use super::faithful_select::CapOrder;

/// Smallest panel, in haplotypes, conditioned as a biobank-size panel: the first
/// size at which the adaptive depth `round(0.066 n_ref)` exceeds the default `kpbwt`
/// 2000, so a panel is "big" for the cap order exactly where it already was for the
/// depth (and, above 3000, for the split). Taken from that rule, not measured:
/// nothing between 6,332 and 75,552 haplotypes has been measured.
pub const BIG_PANEL_MIN_HAPS: usize = 30_311;

/// The cap order a biobank-size panel gets when `LCWGS_QUAL_TRUNC` is unset.
pub const BIG_PANEL_ORDER: CapOrder = CapOrder::Score;

/// Its depth when `LCWGS_KPBWT` is unset.
pub const BIG_PANEL_KPBWT: usize = 2000;

/// The cap order of the small-panel profile (a panel below the boundary).
pub const SMALL_PANEL_ORDER: CapOrder = CapOrder::G2;

/// The SPLIT deep pass of a biobank-size panel, when the coverage gate engages the
/// split (each part yields to its own knob, `pipeline::split_plan`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BigSplit {
    /// Panel-MAF band `[lo, hi)` whose sites take the deep pass's genotypes.
    pub band: (f64, f64),
    /// The deep pass's `k_max`.
    pub kmax: usize,
    /// The deep pass's conditioning depth.
    pub kpbwt: usize,
}

/// Panel MAF 0.5-10% at the depth-2000 / `k_max` 3000 pass (= a whole
/// `LCWGS_KPBWT=2000` run's computation).
pub const BIG_PANEL_SPLIT: BigSplit = BigSplit { band: (0.005, 0.10), kmax: 3000, kpbwt: 2000 };
// The deep pass's depth leaves k_max room for the rare carriers.
const _: () = assert!(BIG_PANEL_SPLIT.kpbwt < BIG_PANEL_SPLIT.kmax);

/// Which knobs the caller set explicitly (an explicit knob always wins).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Explicit {
    /// `LCWGS_KPBWT` is set.
    pub kpbwt: bool,
    /// `LCWGS_QUAL_TRUNC` is set to a non-empty value, or the caller supplied a cap plan.
    pub order: bool,
    /// `LCWGS_BIG_PANEL` is `0`/`off`/`false`/`no`/`n`: the index order (and the old
    /// SPLIT) on every panel.
    pub gate_off: bool,
    /// `LCWGS_BIG_PANEL=order`: GLIMPSE2's rank order, with the old SPLIT.
    pub split_off: bool,
    /// `LCWGS_BIG_PANEL=rank`: the 2.0.0-rc8 conditioning (GLIMPSE2's rank order at the
    /// adaptive depth with [`BIG_PANEL_SPLIT`], rare carriers, one chain).
    pub rank: bool,
    /// `LCWGS_SMALL_PANEL=old`: a panel below the boundary keeps the previous conditioning.
    pub small_off: bool,
}

impl Explicit {
    pub fn from_env() -> Self {
        Explicit {
            kpbwt: crate::config::present("LCWGS_KPBWT"),
            // Empty = unset: a dumped `--config` round-trips an empty value as unset.
            order: crate::config::raw("LCWGS_QUAL_TRUNC").is_some_and(|v| !v.trim().is_empty()),
            gate_off: crate::config::raw("LCWGS_BIG_PANEL")
                .is_some_and(|v| matches!(v.trim().to_ascii_lowercase().as_str(), "0" | "off" | "false" | "no" | "n")),
            split_off: crate::config::raw("LCWGS_BIG_PANEL").is_some_and(|v| v.trim().eq_ignore_ascii_case("order")),
            rank: crate::config::raw("LCWGS_BIG_PANEL").is_some_and(|v| v.trim().eq_ignore_ascii_case("rank")),
            small_off: crate::config::raw("LCWGS_SMALL_PANEL").is_some_and(|v| v.trim().eq_ignore_ascii_case("old")),
        }
    }
}

/// The run's conditioning depth, cap order and SPLIT parameters, decided once
/// before the chunks start.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Conditioning {
    /// The adaptive depth when `LCWGS_KPBWT` is unset (`None`: keep the given one).
    pub kpbwt: Option<usize>,
    /// The cap order chosen for the run (`None`: the selector reads
    /// `LCWGS_QUAL_TRUNC`, index order by default, or uses the supplied plan).
    pub order: Option<CapOrder>,
    /// The SPLIT deep pass's parameters when the split engages (`None`: the old
    /// SPLIT, band 5-10%, `k_max` 5000, the run's depth). Independent of the order.
    pub split: Option<BigSplit>,
    /// No rare-carrier augmentation and two Gibbs chains of 20 iterations: the
    /// small-panel profile and a biobank-size panel (see the module doc).
    pub two_chains: bool,
}

/// The adaptive depth: `round(0.066 n_ref)` clamped to [2000, 5000] and below the
/// panel size (a depth at or above it makes the sparse-PBWT allocation
/// short-circuit, see `faithful_select.rs`).
pub fn adaptive_kpbwt(n_ref: usize) -> usize {
    ((n_ref as f64 * 0.066).round() as usize).clamp(2000, 5000).min(n_ref.saturating_sub(1).max(1))
}

/// Whether a panel of `n_ref` haplotypes is conditioned as biobank-size.
pub fn is_big(n_ref: usize) -> bool { n_ref >= BIG_PANEL_MIN_HAPS }

/// The run's conditioning for a panel of `n_ref` haplotypes; `soft`: the run's
/// likelihoods are soft (below the coverage gate).
pub fn resolve(n_ref: usize, explicit: Explicit, soft: bool) -> Conditioning {
    let big = is_big(n_ref);
    // The panel's own cap order, unless one is given or `LCWGS_BIG_PANEL=0`.
    let own_order = !explicit.order && !explicit.gate_off;
    let small = !big && own_order && !explicit.small_off && soft;
    let score = big && own_order && !explicit.split_off && !explicit.rank;
    Conditioning {
        kpbwt: (!explicit.kpbwt).then(|| if score { BIG_PANEL_KPBWT } else { adaptive_kpbwt(n_ref) }),
        order: match (score, big) {
            (true, _) => Some(BIG_PANEL_ORDER),
            (_, true) => own_order.then_some(CapOrder::G2),
            _ => small.then_some(SMALL_PANEL_ORDER),
        },
        split: (big && !score && !explicit.gate_off && !explicit.split_off).then_some(BIG_PANEL_SPLIT),
        two_chains: small || score,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const NONE: Explicit = Explicit { kpbwt: false, order: false, gate_off: false, split_off: false, rank: false, small_off: false };
    const SPLIT: Option<BigSplit> = Some(BIG_PANEL_SPLIT);

    #[test]
    fn boundary_is_where_the_adaptive_depth_leaves_the_default() {
        // The gate starts exactly where the adaptive rule first deepens the cap.
        assert_eq!(adaptive_kpbwt(BIG_PANEL_MIN_HAPS - 1), 2000);
        assert!(adaptive_kpbwt(BIG_PANEL_MIN_HAPS) > 2000);
        for n in [2, 1000, 4478, 4796, 6332, 20_000, BIG_PANEL_MIN_HAPS - 1] { assert!(!is_big(n), "{n}"); }
        // Every panel from 2,001 haplotypes up to the boundary has the default depth.
        for n in [2001, 4478, 4796, 6332, 20_000, 30_000, BIG_PANEL_MIN_HAPS - 1] { assert_eq!(adaptive_kpbwt(n), 2000, "{n}"); }
        for n in [BIG_PANEL_MIN_HAPS, 75_552, 171_054] { assert!(is_big(n), "{n}"); }
        assert_eq!(adaptive_kpbwt(75_552), 4986);
        assert_eq!(adaptive_kpbwt(171_054), 5000);
        // Tiny panels stay below their own size.
        assert_eq!(adaptive_kpbwt(1500), 1499);
    }

    #[test]
    fn small_panels_take_the_small_panel_profile() {
        // 1000 Genomes-size panels: depth 2000, the profile with its rank order; an explicit
        // order, LCWGS_BIG_PANEL=0 or LCWGS_SMALL_PANEL=old keep the selector's own order.
        let small = Conditioning { kpbwt: Some(2000), order: Some(SMALL_PANEL_ORDER), split: None, two_chains: true };
        let old = Conditioning { order: None, two_chains: false, ..small };
        for n in [4478, 4796, 6332, BIG_PANEL_MIN_HAPS - 1] {
            assert_eq!(resolve(n, NONE, true), small, "{n}");
            assert_eq!(resolve(n, Explicit { kpbwt: true, ..NONE }, true), Conditioning { kpbwt: None, ..small });
            assert_eq!(resolve(n, Explicit { split_off: true, ..NONE }, true), small);
            for off in [Explicit { order: true, ..NONE }, Explicit { gate_off: true, ..NONE }, Explicit { small_off: true, ..NONE }] {
                assert_eq!(resolve(n, off, true), old, "{n}");
            }
        }
        // LCWGS_SMALL_PANEL=old leaves a biobank-size panel alone.
        assert_eq!(resolve(75_552, Explicit { small_off: true, ..NONE }, true), resolve(75_552, NONE, true));
        // Confident likelihoods keep the selector's own order on a small panel; a big panel's
        // conditioning does not depend on them.
        assert_eq!(resolve(6332, NONE, false), Conditioning { kpbwt: Some(2000), order: None, split: None, two_chains: false });
        assert_eq!(resolve(75_552, NONE, false), resolve(75_552, NONE, true));
    }

    const SCORE: Conditioning = Conditioning { kpbwt: Some(2000), order: Some(CapOrder::Score), split: None, two_chains: true };

    #[test]
    fn big_panels_get_the_score_order_at_depth_2000() {
        for n in [BIG_PANEL_MIN_HAPS, 75_552, 171_054] {
            for soft in [true, false] { assert_eq!(resolve(n, NONE, soft), SCORE, "{n}"); }
        }
    }

    #[test]
    fn rank_restores_the_rc8_conditioning() {
        let rank = Explicit { rank: true, ..NONE };
        for (n, k) in [(BIG_PANEL_MIN_HAPS, 2001), (75_552, 4986), (171_054, 5000)] {
            assert_eq!(resolve(n, rank, true), Conditioning { kpbwt: Some(k), order: Some(CapOrder::G2), split: SPLIT, two_chains: false });
        }
        assert_eq!(resolve(6332, rank, true), resolve(6332, NONE, true));
    }

    #[test]
    fn explicit_knobs_win_part_by_part() {
        let n = 75_552;
        assert_eq!(resolve(n, Explicit { kpbwt: true, ..NONE }, true), Conditioning { kpbwt: None, ..SCORE });
        // An explicit order (or a supplied plan) takes the order only: the split is the panel's.
        assert_eq!(resolve(n, Explicit { order: true, ..NONE }, true), Conditioning { kpbwt: Some(4986), order: None, split: SPLIT, two_chains: false });
        assert_eq!(resolve(n, Explicit { kpbwt: true, order: true, ..NONE }, true), Conditioning { kpbwt: None, order: None, split: SPLIT, two_chains: false });
    }

    #[test]
    fn big_panel_split_is_the_depth_2000_pass_on_0_5_to_10_percent() {
        // The deep pass of a whole LCWGS_KPBWT=2000 run: depth 2000 under the default k_max 3000.
        assert_eq!(BIG_PANEL_SPLIT, BigSplit { band: (0.005, 0.10), kmax: 3000, kpbwt: 2000 });
        // `order` keeps the rank order and the old split; 0/off restores both.
        assert_eq!(resolve(75_552, Explicit { split_off: true, ..NONE }, true),
            Conditioning { kpbwt: Some(4986), order: Some(CapOrder::G2), split: None, two_chains: false });
        assert_eq!(resolve(75_552, Explicit { gate_off: true, split_off: true, ..NONE }, true),
            Conditioning { kpbwt: Some(4986), order: None, split: None, two_chains: false });
    }

    #[test]
    fn gate_off_restores_the_index_order() {
        assert_eq!(resolve(75_552, Explicit { gate_off: true, ..NONE }, true), Conditioning { kpbwt: Some(4986), order: None, split: None, two_chains: false });
        assert_eq!(resolve(75_552, Explicit { gate_off: true, kpbwt: true, ..NONE }, true), Conditioning { kpbwt: None, order: None, split: None, two_chains: false });
    }
}
