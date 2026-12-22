//! Column groups for forward differences: which bodies' columns can be
//! perturbed in one residual evaluation. The integrator's iteration matrix,
//! the static solve's tangent stiffness, and the modal and energy analyses
//! difference on them.

use std::collections::BTreeSet;

use crate::force::ForceElement;
use crate::kinematics::{joint_slots, Problem};

/// A distance-2 colouring of the body coupling graph (two bodies are
/// coupled when one joint, coupler, driver or force element involves both).
/// The dynamic rows of body `s` depend only on the accelerations of `s` and
/// its neighbours, so bodies more than two links apart can be perturbed in
/// one residual evaluation and every row still sees one perturbed column —
/// the same differences as perturbing column by column (Curtis–Powell–Reid).
/// A chain needs three colours, whatever its length. The static solve's
/// tangent stiffness is differenced on the same groups: its rows couple the
/// same bodies.
pub(crate) struct Coloring {
    /// Free body slots per colour.
    pub(crate) groups: Vec<Vec<usize>>,
    /// Closed neighbourhood of every slot (itself included).
    pub(crate) neighbors: Vec<Vec<usize>>,
}

impl Coloring {
    pub(crate) fn new(problem: &Problem) -> Self {
        let sys = problem.sys;
        let n = problem.n_bodies();
        let mut adj: Vec<BTreeSet<usize>> = (0..n).map(|s| BTreeSet::from([s])).collect();
        let mut couple = |slots: &[usize]| {
            for &a in slots {
                for &b in slots {
                    adj[a].insert(b);
                }
            }
        };
        for group in &problem.groups {
            couple(&group.slots);
        }
        for element in sys.forces.values() {
            couple(&element_slots(problem, element));
        }
        let free = |s: usize| problem.col_of[s].is_some();
        let mut color = vec![usize::MAX; n];
        let mut groups: Vec<Vec<usize>> = Vec::new();
        for t in (0..n).filter(|&t| free(t)) {
            // Conflicts: bodies sharing a row-carrying (free) neighbour.
            let used: BTreeSet<usize> = adj[t]
                .iter()
                .filter(|&&s| free(s))
                .flat_map(|&s| adj[s].iter().map(|&u| color[u]))
                .filter(|&c| c != usize::MAX)
                .collect();
            let c = (0..).find(|c| !used.contains(c)).expect("a free colour");
            color[t] = c;
            if c == groups.len() {
                groups.push(Vec::new());
            }
            groups[c].push(t);
        }
        Self {
            groups,
            neighbors: adj.into_iter().map(|s| s.into_iter().collect()).collect(),
        }
    }
}

/// The body slots a force element's loads depend on and act on (ascending):
/// its markers' bodies, and the bodies of the joints it measures, loads or
/// rubs.
pub(crate) fn element_slots(problem: &Problem, element: &ForceElement) -> Vec<usize> {
    let sys = problem.sys;
    let mut slots: Vec<usize> = element
        .markers()
        .iter()
        .map(|&m| problem.marker_slot(m))
        .collect();
    let joints = element.measured_joint().into_iter().chain(element.loaded_joint());
    for joint in joints.map(|(joint, _)| joint).chain(element.friction_joint()) {
        slots.extend(joint_slots(sys, &problem.slot_of, joint));
    }
    slots.sort_unstable();
    slots.dedup();
    slots
}
