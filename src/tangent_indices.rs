//! A tangent table has four scalars per half-edge on the wire, three
//! consecutive tangent vectors per triangle inside the kernel.
#[cfg(verus_keep_ghost)]
use vstd::prelude::*;

#[cfg_attr(verus_keep_ghost, verus_spec(ok =>
    ensures ok == (values == 0 || values == 4*edges),
))]
pub(crate) fn valid(values: usize, edges: usize) -> bool {
    values == 0 || (values % 4 == 0 && values / 4 == edges)
}

#[cfg_attr(verus_keep_ghost, verus_spec(r =>
    requires 12*(tri+1) <= input.len(), corner < 3,
    ensures forall|j:int| 0 <= j < 4 ==> #[trigger] r@[j] == input@[12*tri+4*corner+j],
))]
pub(crate) fn row<T: Copy>(input: &[T], tri: usize, corner: usize) -> [T; 4] {
    let i = 12 * tri + 4 * corner;
    [input[i], input[i + 1], input[i + 2], input[i + 3]]
}

#[cfg_attr(verus_keep_ghost, verus_spec(r =>
    requires 3*(tri+1) <= input.len(),
    ensures forall|j:int| 0 <= j < 3 ==> #[trigger] r@[j] == input@[3*tri+j],
))]
pub(crate) fn face<T: Copy>(input: &[T], tri: usize) -> [T; 3] {
    let i = 3 * tri;
    [input[i], input[i + 1], input[i + 2]]
}

/// Compact an increasing list in place. The next source triple is
/// always at or beyond the write cursor, including after a long gap.
#[cfg_attr(verus_keep_ghost,verus_spec(
    requires 3*keep.len() <= old(data)@.len() <= usize::MAX,
        forall|i:int| 0 <= i < keep.len() ==> i <= #[trigger] keep@[i] && 3*keep@[i]+3 <= old(data)@.len(),
    ensures final(data)@.len() == 3*keep.len(),
        forall|j:int| 0 <= j < 3*keep.len() ==> #[trigger] final(data)@[j] == old(data)@[3*keep@[j/3]+j%3],
))]
pub(crate) fn retain<T: Copy>(data: &mut Vec<T>, keep: &[usize]) {
    let mut i = 0;
    #[cfg_attr(verus_keep_ghost,verus_spec(
        invariant i <= keep.len(), 3*keep.len() <= data@.len() == old(data)@.len() <= usize::MAX,
            forall|k:int| 0 <= k < keep.len() ==> k <= #[trigger] keep@[k] && 3*keep@[k]+3 <= old(data)@.len(),
            forall|j:int| 0 <= j < 3*i ==> #[trigger] data@[j] == old(data)@[3*keep@[j/3]+j%3],
            forall|j:int| 3*i <= j < data@.len() ==> #[trigger] data@[j] == old(data)@[j],
        decreases keep.len()-i
    ))]
    while i < keep.len() {
        let t = face(data, keep[i]);
        data[3 * i] = t[0];
        data[3 * i + 1] = t[1];
        data[3 * i + 2] = t[2];
        i += 1;
    }
    data.truncate(3 * i);
}
