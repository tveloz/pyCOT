"""
pyCOT.analysis.cognitive_domain — the cognitive domain of a chemical
organization, its cognitive control, and its extended domain.

  cognitive domain   V_X = {v > 0 on R_X : S v >= 0}: the complete processes
                     by which X maintains itself (domain.py).
  repertoire         S·V_X is supported on F (Decomposition Theorem); X \\ F is
                     the union of supports of the conservation laws of X
                     (Proposition A), the part X carries but cannot restore.
  cognitive control  challenges d with some v > 0, S v + d >= 0; for an
                     organization exactly those with y^T d >= 0 for every
                     conservation law y (Proposition B). With bounded rates:
                     tolerance, recovery times, Pareto trade-offs (control.py).
  extended domain    complete processes by which X steers itself to a smaller
                     organization or dissolves (transitions.py), with Farkas
                     obstructions, and attribution of losses to X or to the
                     environment.

Typical use
-----------
    from pyCOT.analysis.organizations import compute_organizations
    from pyCOT.analysis.cognitive_domain import *
    res = compute_organizations(rn)
    X = res.organizations[-1]
    sp = process_space_of(res, X)
    repertoire(sp).conserved, [str(l) for l in conservation_laws(sp)]
    cognitive_control(sp, {"s1": -1.0})
    destinations(res, X)
"""
from .space import ProcessSpace, process_space, process_space_of
from .domain import (ProcessClass, classify_process, in_cognitive_domain, domain_witness,
                     is_self_maintaining, Repertoire, repertoire, ConservationLaw,
                     conservation_laws, elementary_modes)
from .control import (ControlResult, cognitive_control, tolerance, recovery_time,
                      capacity_profile, pareto_slice)
from .cone import CircuitBlock, CognitiveCone, cognitive_cone, response_polyhedron
from .transitions import (TransitionResult, transition, Destination, destinations,
                          retreat_options, Attribution, attribute)

__all__ = [
    "ProcessSpace", "process_space", "process_space_of",
    "ProcessClass", "classify_process", "in_cognitive_domain", "domain_witness",
    "is_self_maintaining", "Repertoire", "repertoire", "ConservationLaw",
    "conservation_laws", "elementary_modes",
    "ControlResult", "cognitive_control", "tolerance", "recovery_time",
    "capacity_profile", "pareto_slice",
    "CircuitBlock", "CognitiveCone", "cognitive_cone", "response_polyhedron",
    "TransitionResult", "transition", "Destination", "destinations",
    "retreat_options", "Attribution", "attribute",
]
