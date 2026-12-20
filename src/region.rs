//! Material membership and oriented boundary extraction for Boolean cells.
#[cfg(verus_keep_ghost)]
use vstd::prelude::*;

#[cfg_attr(verus_keep_ghost, verus_verify)]
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum OpType {
    Add,
    Subtract,
    Intersect,
}
/// Which winding numbers count as solid material.
///
/// The robust engine labels every cell of the arrangement with a winding
/// number per operand; this rule turns that integer into "inside" or
/// "outside". It is a *robust-engine* semantic only — the exact engine has no
/// winding labels to reinterpret and ignores the rule entirely.
#[cfg_attr(verus_keep_ghost, verus_verify)]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum WindingRule {
    /// `w >= 1` (default). Inside-out geometry (negative winding) is not
    /// material, so an inverted region of a self-intersecting scan is
    /// discarded — the mathematically standard interpretation of orientation.
    #[default]
    Positive,
    /// `w != 0`. Inside-out geometry is kept as solid, matching the intent of
    /// scans and CAD exports whose shells are wound inconsistently. Chosen
    /// per call for models where dropping the inverted chunk is not what the
    /// user wants.
    Nonzero,
}
/// Does a cell with this winding vector lie inside the operation's result?
///
/// The winding rule decides what "inside an operand" means: under
/// [`WindingRule::Positive`] each operand's solid is `{w ≥ 1}`, so a negative
/// winding is inverted geometry and never material; under
/// [`WindingRule::Nonzero`] it is `{w ≠ 0}`, so an inside-out region counts as
/// solid. Only this predicate changes — the winding numbers themselves are
/// rule-independent.
///
/// Expressing every operation as one predicate on the winding vector is what
/// lets subtraction drop its operand-flip trick: P − Q is just "inside P and
/// not inside Q".
#[cfg_attr(verus_keep_ghost,verus_spec(r=>ensures r==material(op,rule,w),))]
pub fn in_result(op: OpType, rule: WindingRule, w: [i32; 2]) -> bool {
    let a = inside(rule, w[0]);
    let b = inside(rule, w[1]);
    match op {
        OpType::Add => a || b,
        OpType::Intersect => a && b,
        OpType::Subtract => a && !b,
    }
}

#[cfg_attr(verus_keep_ghost,verus_spec(r=>ensures r==filled(rule,v),))]
fn inside(rule: WindingRule, v: i32) -> bool {
    match rule {
        WindingRule::Positive => v >= 1,
        WindingRule::Nonzero => v != 0,
    }
}

#[cfg(verus_keep_ghost)]
verus! {
pub open spec fn filled(rule:WindingRule,v:i32)->bool {
    v>0 || (rule is Nonzero && v<0)
}

pub open spec fn material(op:OpType,rule:WindingRule,w:[i32;2])->bool {
    let p=filled(rule,w[0]);
    let q=filled(rule,w[1]);
    if op is Add {p||q} else {p && (q == (op is Intersect))}
}

pub(crate) open spec fn sign(r:Option<([u32;3],bool)>)->int {
    match r {None=>0, Some((_,true))=>-1,Some((_,false))=>1}
}

pub(crate) open spec fn label(op:OpType,rule:WindingRule,w:[i32;2])->int {
    if material(op,rule,w){1}else{0}
}

// For an ordered cycle of labelled cells around an edge, each
// traversal of a wall adds the signed incidence of the emitted face.
// A closed walk balances both directions even at coincident sheets.
proof fn balance(op:OpType,rule:WindingRule,cells:Seq<[i32;2]>,walls:Seq<Option<([u32;3],bool)>>)
    requires cells.len()==walls.len()+1,
        forall|i:int|0<=i<walls.len()==>sign(#[trigger] walls[i])==
            label(op,rule,cells[i])-label(op,rule,cells[i+1]),
    ensures incidence(walls)==label(op,rule,cells[0])-label(op,rule,cells.last()),
        cells[0]==cells.last() ==> incidence(walls)==0,
    decreases walls.len(),
{
    if walls.len()>0 {
        let k=walls.len()-1;
        assert(sign(walls[k])==label(op,rule,cells[k])-label(op,rule,cells[k+1]));
        balance(op,rule,cells.drop_last(),walls.drop_last());
    }
}

spec fn incidence(walls:Seq<Option<([u32;3],bool)>>)->int
    decreases walls.len(),
{
    if walls.len()==0 {0}else{incidence(walls.drop_last())+sign(walls.last())}
}
}

#[cfg_attr(verus_keep_ghost,verus_spec(r=>
    ensures
        sign(r)==label(op,rule,anti)-label(op,rule,normal),
        r.is_some()==(material(op,rule,normal)!=material(op,rule,anti)),
        match r {
            None=>true,
            Some((v,f))=> f==material(op,rule,normal)
                && v[0]==vi[0] && v[1]==(if f{vi[2]}else{vi[1]}) && v[2]==(if f{vi[1]}else{vi[2]}),
        },
))]
pub(crate) fn boundary(
    op: OpType,
    rule: WindingRule,
    normal: [i32; 2],
    anti: [i32; 2],
    vi: [u32; 3],
) -> Option<([u32; 3], bool)> {
    match (in_result(op, rule, normal), in_result(op, rule, anti)) {
        (false, true) => Some((vi, false)),
        (true, false) => Some(([vi[0], vi[2], vi[1]], true)),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn a_subtracted_cavity_faces_inward_and_retains_the_first_corner() {
        let face = [7, 13, 21];
        for rule in [WindingRule::Positive, WindingRule::Nonzero] {
            assert_eq!(
                boundary(OpType::Subtract, rule, [1, 0], [1, 1], face),
                Some(([7, 21, 13], true))
            );
            assert_eq!(boundary(OpType::Add, rule, [1, 0], [1, 1], face), None);
            assert_eq!(
                boundary(OpType::Intersect, rule, [1, 0], [1, 1], face),
                Some((face, false))
            );
        }
        assert_eq!(
            boundary(OpType::Add, WindingRule::Positive, [-1, 0], [0, 0], face),
            None
        );
        assert_eq!(
            boundary(OpType::Add, WindingRule::Nonzero, [-1, 0], [0, 0], face),
            Some(([7, 21, 13], true))
        );
    }
}
