//! Numbering one chunk on several threads.
//!
//! DuckDB parallelizes a scan by row group (about 122,880 rows), so a smaller input runs on one
//! thread, however many DuckDB has. Numbering a sequence takes far longer than DuckDB's own work
//! per row, so [`map`] splits a chunk between the threads DuckDB isn't using. [`BUSY`] counts the
//! threads numbering in this process, and no chunk takes threads beyond the `threads` setting: when
//! DuckDB already runs a pipeline per thread, every chunk stays on its own.

use std::sync::atomic::{AtomicUsize, Ordering};
use std::thread;

/// The most rows a thread claims at a time: many enough that claiming costs nothing next to
/// numbering them.
const MAX_BLOCK: usize = 64;

/// The rows a thread claims at a time out of `items`: about two blocks per thread, so that a small
/// chunk is spread over every thread too (100 rows on 48 threads in blocks of 2, not 2 blocks of
/// 64), but no more than [`MAX_BLOCK`].
fn block_size(items: usize, threads: usize) -> usize {
    items.div_ceil(2 * threads.max(1)).clamp(1, MAX_BLOCK)
}

/// The threads numbering a chunk in this process, the ones that called [`map`] included.
static BUSY: AtomicUsize = AtomicUsize::new(0);

/// Threads claimed from [`BUSY`], given back when dropped, even on a panic.
struct Claim(usize);

impl Claim {
    /// The calling thread, and up to `helpers` more while fewer than `threads` are busy.
    fn new(helpers: usize, threads: usize) -> Self {
        let mut busy = BUSY.load(Ordering::Relaxed);
        loop {
            let claimed = 1 + helpers.min(threads.saturating_sub(busy + 1));
            match BUSY.compare_exchange_weak(
                busy,
                busy + claimed,
                Ordering::AcqRel,
                Ordering::Relaxed,
            ) {
                Ok(_) => return Self(claimed),
                Err(current) => busy = current,
            }
        }
    }
}

impl Drop for Claim {
    fn drop(&mut self) {
        BUSY.fetch_sub(self.0, Ordering::AcqRel);
    }
}

/// `f` of every item, in order, on at most `threads` threads in all.
pub(crate) fn map<T: Sync, R: Send>(
    items: &[T],
    threads: usize,
    f: impl Fn(&T) -> R + Sync,
) -> Vec<R> {
    let block_rows = block_size(items.len(), threads);
    let blocks = items.len().div_ceil(block_rows);
    let claim = Claim::new(blocks.saturating_sub(1), threads);
    if claim.0 == 1 {
        return items.iter().map(f).collect();
    }

    // Each thread claims the next block until none are left, and keeps the blocks it numbered
    let next = AtomicUsize::new(0);
    let work = || {
        let mut done = Vec::new();
        loop {
            let block = next.fetch_add(1, Ordering::Relaxed);
            if block >= blocks {
                return done;
            }
            let start = block * block_rows;
            let end = (start + block_rows).min(items.len());
            done.push((block, items[start..end].iter().map(&f).collect::<Vec<R>>()));
        }
    };
    let mut done = thread::scope(|scope| {
        // A helper that can't start (no threads on WebAssembly without pthreads, or the process is
        // out of them) loses nothing: the threads that did start claim its blocks.
        let helpers: Vec<_> = (1..claim.0)
            .filter_map(|_| thread::Builder::new().spawn_scoped(scope, work).ok())
            .collect();
        let mut done = work();
        for helper in helpers {
            done.extend(
                helper
                    .join()
                    .unwrap_or_else(|panic| std::panic::resume_unwind(panic)),
            );
        }
        done
    });
    drop(claim);

    done.sort_unstable_by_key(|(block, _)| *block);
    done.into_iter().flat_map(|(_, rows)| rows).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn keeps_order_on_many_threads() {
        let items: Vec<usize> = (0..10_000).collect();
        assert_eq!(
            map(&items, 8, |i| i * 2),
            items.iter().map(|i| i * 2).collect::<Vec<_>>()
        );
    }

    #[test]
    fn one_thread_stays_on_the_caller() {
        let caller = thread::current().id();
        let items: Vec<usize> = (0..1_000).collect();
        assert!(
            map(&items, 1, |_| thread::current().id() == caller)
                .into_iter()
                .all(|on| on)
        );
    }

    #[test]
    fn blocks_spread_a_chunk_over_every_thread() {
        assert_eq!(block_size(100, 48), 2);
        assert_eq!(block_size(2048, 48), 22);
        assert_eq!(block_size(2048, 8), 64);
        assert_eq!(block_size(1, 48), 1);
        assert_eq!(block_size(0, 48), 1);
        assert_eq!(block_size(10, 0), 5);
    }

    #[test]
    fn small_inputs() {
        assert!(map(&[] as &[u8], 8, |&b| b).is_empty());
        assert_eq!(map(&[1, 2, 3], 8, |i| i + 1), [2, 3, 4]);
    }
}
