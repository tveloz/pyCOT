"""
space.py — The process space of a semi-organization X.

Everything in this package works on a ProcessSpace: the stoichiometric
matrix S restricted to the species of X (rows) and to R_X, the reactions
whose reactants lie in X (columns), together with the names of both. A
process is a vector v over R_X; its net effect on X is S v.

Constructors
------------
ProcessSpace(S, species, reactions)        plain matrix (toy examples)
process_space(rn, species_names)            from a ReactionNetwork and a
                                            species set (closure is checked)
process_space_of(org_result, so)            from compute_organizations output
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Iterable, Mapping

import numpy as np


@dataclass(frozen=True)
class ProcessSpace:
    S: np.ndarray
    species: tuple
    reactions: tuple
    _sp_index: dict = field(default=None, repr=False, compare=False)

    def __post_init__(self):
        S = np.asarray(self.S, dtype=float)
        object.__setattr__(self, "S", S)
        if S.ndim != 2 or S.shape != (len(self.species), len(self.reactions)):
            raise ValueError(f"S has shape {S.shape}, expected "
                             f"({len(self.species)}, {len(self.reactions)})")
        object.__setattr__(self, "_sp_index", {s: i for i, s in enumerate(self.species)})

    @property
    def n_species(self) -> int:
        return self.S.shape[0]

    @property
    def n_reactions(self) -> int:
        return self.S.shape[1]

    def idx(self, names: Iterable[str]) -> list[int]:
        """Row indices of the given species names."""
        try:
            return [self._sp_index[s] for s in names]
        except KeyError as e:
            raise KeyError(f"species {e} is not in this process space") from None

    def species_vector(self, values: Mapping[str, float] | np.ndarray) -> np.ndarray:
        """A species-space vector from a {name: value} mapping (missing = 0)."""
        if isinstance(values, Mapping):
            out = np.zeros(self.n_species)
            for s, x in values.items():
                out[self.idx([s])[0]] = x
            return out
        out = np.asarray(values, dtype=float)
        if out.shape != (self.n_species,):
            raise ValueError(f"expected a vector of length {self.n_species}")
        return out

    def names(self, mask: np.ndarray) -> tuple:
        """Species names selected by a boolean row mask."""
        return tuple(s for s, m in zip(self.species, mask) if m)


def process_space(rn, species_names: Iterable[str], check_closure: bool = True) -> ProcessSpace:
    """
    Process space of the species set X in a pyCOT ReactionNetwork.

    R_X = reactions whose reactants (support) lie in X, inflow reactions
    included. If check_closure, raise ValueError when some reaction of R_X
    produces a species outside X (then X is not closed and is not a
    semi-organization).
    """
    X = set(species_names)
    M = rn.stoichiometry_matrix()
    sp_all = list(M.species)
    rx_all = list(M.reactions)
    missing = X - set(sp_all)
    if missing:
        raise KeyError(f"unknown species: {sorted(missing)}")
    cols, outside = [], set()
    for r in rn.reactions():
        if set(r.support_names()) <= X:
            cols.append(rx_all.index(r.name()))
            outside |= set(r.products_names()) - X
    if check_closure and outside:
        raise ValueError(f"species set is not closed; R_X produces {sorted(outside)}")
    rows = sorted(sp_all.index(s) for s in X)
    cols = sorted(cols)
    S = np.asarray(M, dtype=float)[np.ix_(rows, cols)]
    return ProcessSpace(S, tuple(sp_all[i] for i in rows), tuple(rx_all[j] for j in cols))


def process_space_of(org_result, so) -> ProcessSpace:
    """Process space of a SemiOrganization `so` from compute_organizations."""
    return process_space(org_result.rn, so.species_names)
