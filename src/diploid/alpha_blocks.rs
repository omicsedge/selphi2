//! Which forward states a phasing window keeps for its backward pass.
//!
//! The backward needs the forward state at the end of every segment, from the last
//! to the first. A window keeps them all while they fit in [`alpha_store_bytes`].
//! A longer one (an arm whose centromere is dense in heterozygotes stays one
//! window, tens of thousands of segments long) keeps its last block of segments
//! and the end of each earlier block; the backward replays a block from the end of
//! the one before when it gets there, with the forward's own kernels, so the bits
//! are the same and the cost is at most one more forward pass.

use super::params::HAP_NUMBER;

/// Bytes of forward states one window's HMM keeps (`SELPHI_DIPLOID_ALPHA_STORE_MB`).
fn alpha_store_bytes() -> usize {
    static BYTES: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *BYTES.get_or_init(|| crate::config::usize_or("SELPHI_DIPLOID_ALPHA_STORE_MB", 2048) << 20)
}

/// A window's segments (`rel`, counted from its first) in blocks of `block`
/// counted from its end, and the stored state each one's forward end is in:
/// `0..block` hold the block the backward is in, the next ones the last segment
/// of every block but the window's last.
#[derive(Clone, Copy, Default)]
pub(super) struct AlphaBlocks {
    n_segs: usize,
    block: usize,
}

impl AlphaBlocks {
    /// The largest block that fits, with the ends of the others, in the store's
    /// bytes; about `sqrt(n_segs)`, the least memory, when none does.
    pub(super) fn new(n_segs: usize, state_bytes: usize) -> Self {
        Self::within(n_segs, alpha_store_bytes() / state_bytes.max(1))
    }

    fn within(n_segs: usize, max_states: usize) -> Self {
        if n_segs <= max_states { return Self { n_segs, block: n_segs }; }
        let least = n_segs.isqrt();
        let mut blocks = Self { n_segs, block: max_states.max(least) };
        while blocks.block > least && blocks.n_states() > max_states { blocks.block -= 1; }
        blocks
    }

    /// Tests: blocks of `block` segments, whatever fits.
    #[cfg(test)]
    pub(super) fn of(n_segs: usize, block: usize) -> Self { Self { n_segs, block: block.min(n_segs) } }

    /// States stored.
    pub(super) fn n_states(&self) -> usize { self.block + self.n_segs.div_ceil(self.block) - 1 }

    /// Whether `rel` is the last segment of a block before the window's last.
    fn ends_earlier_block(&self, rel: usize) -> bool {
        let from_end = self.n_segs - 1 - rel;
        from_end >= self.block && from_end.is_multiple_of(self.block)
    }

    /// Whether the forward pass stores segment `rel`; the others wait for their replay.
    pub(super) fn stored_by_forward(&self, rel: usize) -> bool {
        self.n_segs - 1 - rel < self.block || self.ends_earlier_block(rel)
    }

    /// The stored state segment `rel`'s forward end is in.
    pub(super) fn slot(&self, rel: usize) -> usize {
        let from_end = self.n_segs - 1 - rel;
        if self.ends_earlier_block(rel) { self.block + from_end / self.block - 1 }
        else { self.block - 1 - from_end % self.block }
    }

    /// The segments to replay when the backward enters segment `rel`: the rest of
    /// its block when `rel` ends one the forward did not store, else none.
    pub(super) fn replay_range(&self, rel: usize) -> std::ops::Range<usize> {
        if self.ends_earlier_block(rel) { (rel + 1).saturating_sub(self.block)..rel } else { rel..rel }
    }
}

/// `n_slots` slots for states of `len` values, reusing the last window's. Slots
/// keep a longer state's capacity only while the store stays within its bytes.
pub(super) fn reuse_slots(store: &mut Vec<Vec<f32>>, n_slots: usize, len: usize) {
    reuse_slots_within(store, n_slots, len, alpha_store_bytes());
}

fn reuse_slots_within(store: &mut Vec<Vec<f32>>, n_slots: usize, len: usize, max_bytes: usize) {
    store.resize(n_slots, Vec::new());
    let held: usize = store.iter().map(|s| s.capacity().max(len)).sum();
    if held * 4 > max_bytes {
        for s in store.iter_mut().filter(|s| s.capacity() > len) { *s = Vec::new(); }
    }
}

/// Upper bound on the bytes of f32 forward states kept for a window of `n_segs`
/// segments and up to `k` conditioning haplotypes, with the backward's state set
/// aside during a replay.
pub(super) fn alpha_store_bound(n_segs: usize, k: usize) -> usize {
    let state = k * HAP_NUMBER * 4;
    let full = n_segs * state;
    if full <= alpha_store_bytes() { return full; }
    full.min(alpha_store_bytes().max((2 * n_segs.isqrt() + 1) * state)) + state + k * 4
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A window of more, shorter states does not add them to the longer ones'
    /// memory beyond the store's bytes; within them the memory is reused.
    #[test]
    fn reused_slots_stay_within_the_store() {
        for (max_bytes, kept) in [(64 * 4, false), (1000, true)] {
            let mut store = vec![vec![0.0f32; 16]; 4];
            reuse_slots_within(&mut store, 8, 8, max_bytes);
            assert_eq!(store.len(), 8);
            assert_eq!(store[0].capacity() >= 16, kept);
        }
    }

    /// Walked as the forward and the backward walk it, every segment's state is in
    /// its slot when the backward reads it, within the states allowed.
    #[test]
    fn every_state_is_there_when_read() {
        for n_segs in (1usize..40).chain([997, 1000, 37_627]) {
            for max in [1usize, 2, 3, 7, 20, 64, 900, 5_334, 40_000] {
                let b = AlphaBlocks::within(n_segs, max);
                assert!(b.n_states() <= max.max(2 * n_segs.isqrt() + 1).min(n_segs), "{n_segs} segments, {max} states");
                let mut store = vec![usize::MAX; b.n_states()];
                for rel in 0..n_segs { if b.stored_by_forward(rel) { store[b.slot(rel)] = rel; } }
                let mut replayed = 0usize;
                for rel in (0..n_segs).rev() {
                    let r = b.replay_range(rel);
                    if !r.is_empty() && r.start > 0 { assert_eq!(store[b.slot(r.start - 1)], r.start - 1); }
                    replayed += r.len();
                    for s in r { store[b.slot(s)] = s; }
                    assert_eq!(store[b.slot(rel)], rel);
                    if rel > 0 { assert_eq!(store[b.slot(rel - 1)], rel - 1, "{n_segs} segments, {max} states"); }
                }
                assert!(replayed < n_segs && (n_segs > max || replayed == 0));
            }
        }
    }
}
