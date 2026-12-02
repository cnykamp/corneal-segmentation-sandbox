import numpy as np

from corneal_ctmc.analysis import dead_edge_ratio, largest_dead_component_fraction


def test_largest_dead_component_fraction_uses_neighbor_stack():
    neighbours = np.array([[1, -1], [0, 2], [1, 3], [2, -1]], dtype=int)
    alive = np.array([0, 0, 1, 0], dtype=np.uint8)
    assert largest_dead_component_fraction(neighbours, alive) == 2 / 3


def test_dead_edge_ratio_is_one_for_two_of_four_dead_in_path():
    neighbours = np.array([[1, -1], [0, 2], [1, 3], [2, -1]], dtype=int)
    alive = np.array([0, 0, 1, 1], dtype=np.uint8)
    value = dead_edge_ratio(neighbours, alive)
    assert value == 4.0 / 3.0