//! Finite witnesses used by all three shadow kernels. Record the
//! first sample and the first subsequent sample on the opposite side.
#[cfg(verus_keep_ghost)]
use vstd::prelude::*;

#[cfg_attr(verus_keep_ghost, verus_verify)]
#[derive(Clone, Copy)]
pub(crate) enum Bracket {
    Empty,
    One(bool),
    Both,
}

#[cfg_attr(verus_keep_ghost,verus_spec(r=>
    ensures
        r.is_some() ==> r.unwrap()<2,
        (r==Some(0usize)) == ((*old(pair)) is Empty),
        (r==Some(1usize)) == (match *old(pair) {Bracket::One(b)=>b!=side,_=>false}),
        ((*final(pair)) is Both) == (((*old(pair)) is Both) || r==Some(1usize)),
        !((*final(pair)) is Empty),
        match *final(pair) {Bracket::One(b)=>b==side,_=>true},
))]
#[inline]
pub(crate) fn record(pair: &mut Bracket, side: bool) -> Option<usize> {
    match *pair {
        Bracket::Empty => {
            *pair = Bracket::One(side);
            Some(0)
        }
        Bracket::One(previous) if previous != side => {
            *pair = Bracket::Both;
            Some(1)
        }
        _ => None,
    }
}

#[cfg_attr(verus_keep_ghost,verus_spec(r=>
    ensures r==(if equal{negative}else{less}),
))]
#[inline]
pub(crate) fn shadow(equal: bool, less: bool, negative: bool) -> bool {
    (equal && negative) || (!equal && less)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn first_opposite_pair_in_every_five_sample_stream() {
        for mut bits in 0..243 {
            let mut pair = Bracket::Empty;
            let mut slots = [None, None];
            let mut stream = Vec::new();
            for i in 0..5 {
                let state = bits % 3;
                bits /= 3;
                if state == 2 {
                    continue;
                }
                stream.push((i, state));
                if let Some(k) = record(&mut pair, state == 1) {
                    assert!(slots[k].replace(i).is_none());
                }
            }
            assert_eq!(slots[0], stream.first().map(|x| x.0));
            assert_eq!(
                slots[1],
                stream.iter().find(|x| x.1 != stream[0].1).map(|x| x.0)
            );
            assert_eq!(matches!(pair, Bracket::Both), slots[1].is_some());
        }
    }
}
