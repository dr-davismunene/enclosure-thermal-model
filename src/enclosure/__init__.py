"""Steady 2D conduction with internal heat sources and convective boundaries, for enclosure thermal design."""
from .model import Enclosure, compare_to_sensors, solve_steady

__all__ = ["Enclosure", "solve_steady", "compare_to_sensors"]
