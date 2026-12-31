"""Shape and balance descriptors: packing parameter, Griffin HLB, micelle geometry check.

Packing parameter (Israelachvili, Mitchell & Ninham 1976): P = v / (a0 * l)
  v  = volume of the hydrophobic tail, l = its maximum extended length, a0 = head-group area at the interface.
  P < 1/3 spheres, 1/3 to 1/2 rods, 1/2 to 1 flexible bilayers / vesicles, ~1 flat bilayer, > 1 inverted phases.
Tanford (1972) tail formulas for n saturated carbons:  v = 27.4 + 26.9 n  (A^3),  l = 1.5 + 1.265 n  (A).
"""
from __future__ import annotations
import numpy as np


def tanford_tail(n_carbon):
    v = 27.4 + 26.9 * np.asarray(n_carbon, float)
    l = 1.5 + 1.265 * np.asarray(n_carbon, float)
    return v, l


def packing_parameter(v_A3, a0_A2, l_A):
    return np.asarray(v_A3) / (np.asarray(a0_A2) * np.asarray(l_A))


def shape_class(P):
    P = float(P)
    if P < 1 / 3: return "spherical micelle"
    if P < 1 / 2: return "cylindrical (rod) micelle"
    if P < 1.0: return "vesicle / flexible bilayer"
    return "inverted (negative-curvature) phase"


def griffin_hlb(head_mass, total_mass):
    """Griffin 1954: HLB = 20 * (mass of hydrophilic part) / (total mass); valid for non-ionic surfactants."""
    return 20.0 * head_mass / total_mass


def davies_hlb(group_numbers_sum, n_carbon):
    """Davies 1957: HLB = 7 + sum(hydrophilic group numbers) - 0.475 * n_carbon."""
    return 7.0 + group_numbers_sum - 0.475 * n_carbon


def micelle_aggregation_geometric(P, v_A3, l_A):
    """Largest sphere the tail can fill: radius <= l, so N <= (4/3 pi l^3) / v. Upper bound on the aggregation number
    of a spherical micelle; real micelles of Triton-like surfactants are prolate/hydrated and differ."""
    return (4.0 / 3.0) * np.pi * np.asarray(l_A) ** 3 / np.asarray(v_A3)
