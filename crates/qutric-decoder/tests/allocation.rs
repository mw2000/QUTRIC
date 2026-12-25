//! Checks that decoding allocates nothing once the workspace exists. This is the only test in its
//! binary, so no other test thread can allocate while it counts.

#![expect(unsafe_code, reason = "only a global allocator can count allocations")]

use std::{
    alloc::{GlobalAlloc, Layout, System},
    sync::atomic::{AtomicU64, Ordering},
};

use qutric_core::ToricLattice;
use qutric_decoder::{Charge, FlipDecoder, Forest, Growth, Parity, SectorsDecoder, Trit};

static ALLOCATIONS: AtomicU64 = AtomicU64::new(0);

struct CountingAllocator;

// SAFETY: every call goes to `System` with unchanged arguments, so its guarantees carry over. The
// default `realloc` and `alloc_zeroed` call `alloc`, so they are counted too.
unsafe impl GlobalAlloc for CountingAllocator {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        ALLOCATIONS.fetch_add(1, Ordering::Relaxed);
        // SAFETY: the caller upholds the contract of `alloc`.
        unsafe { System.alloc(layout) }
    }

    unsafe fn dealloc(&self, pointer: *mut u8, layout: Layout) {
        // SAFETY: `pointer` came from `System` through `alloc`, with this layout.
        unsafe { System.dealloc(pointer, layout) }
    }
}

#[global_allocator]
static ALLOCATOR: CountingAllocator = CountingAllocator;

#[test]
fn decoding_does_not_allocate() {
    check_allocations::<Parity>();
    check_allocations::<Trit>();
    assert_ne!(ALLOCATIONS.load(Ordering::Relaxed), 0, "the counter must be installed");
}

fn check_allocations<C: Charge>() {
    let lattice = ToricLattice::new(16).expect("the distance is supported");
    let checks = lattice.checks_per_sector();
    for (growth, forest) in [
        (Growth::Weighted, Forest::Search),
        (Growth::Weighted, Forest::Joining),
        (Growth::WeightedEdges, Forest::Search),
        (Growth::Uniform, Forest::Joining),
    ] {
        let decoder = SectorsDecoder::<C>::new(lattice, growth, forest);
        let logicals = vec![1; lattice.qubit_count()];
        let logical_decoder =
            FlipDecoder::<C>::new(lattice.primal_graph(), growth, forest, 1, &logicals)
                .expect("one logical that crosses every edge");
        let mut flips = [0];
        let mut workspace = decoder.workspace();
        let mut correction = vec![0; decoder.shape().output_len];
        let mut syndrome = vec![0; decoder.shape().syndrome_len];
        let mut erasure = vec![0; lattice.qubit_count()];

        let bytes = workspace.heap_bytes();
        let before = ALLOCATIONS.load(Ordering::Relaxed);
        // From a defect on every check, which fills the defect and cluster lists, to a single pair,
        // whose clusters grow furthest. The last pass also erases every edge.
        for spacing in 1..=checks / 2 {
            for sector in syndrome.chunks_exact_mut(checks) {
                sector.fill(0);
                for pair in 0..checks / (2 * spacing) {
                    sector[2 * pair * spacing] = 1;
                    sector[(2 * pair + 1) * spacing] = C::POWER_MAX;
                }
            }
            erasure.fill(u8::from(spacing == checks / 2));
            decoder
                .decode_with_metrics(&mut workspace, &syndrome, Some(&erasure), &mut correction)
                .expect("the charges of every sector cancel in pairs");
            logical_decoder
                .decode(&mut workspace, &syndrome[..checks], Some(&erasure), &mut flips)
                .expect("the charges of every sector cancel in pairs");
        }
        assert_eq!(ALLOCATIONS.load(Ordering::Relaxed) - before, 0, "{growth:?} {forest:?}");
        assert_eq!(workspace.heap_bytes(), bytes, "{growth:?} {forest:?}");
    }
}
