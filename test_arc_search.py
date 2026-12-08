import unittest
from unittest.mock import Mock, patch

from classes import Arc, Courier, Fragment


class ArcSearchTests(unittest.TestCase):
    def test_predecessor_union_keeps_all_distinct_alternatives(self):
        a, b, c = object(), object(), object()
        x, y = Mock(), Mock()
        x.get_pred.return_value = {a, b}
        y.get_pred.return_value = {b, c}
        self.assertEqual(Arc.get_pred_to_arcs({x, y}), {a, b, c})

    def test_successor_union_keeps_all_distinct_options(self):
        a, b, c = object(), object(), object()
        x, y = Mock(), Mock()
        x.get_succ.return_value = {a, b}
        y.get_succ.return_value = {b, c}
        self.assertEqual(Arc.get_succ_to_arcs({x, y}), {a, b, c})

    def test_fragment_union_keeps_all_distinct_delivery_fragments(self):
        x, y = object(), object()
        a, b, c = object(), object(), object()
        with patch.object(Fragment, 'fragments_by_order', {x: {a, b}, y: {b, c}}):
            self.assertEqual(Fragment.get_fragments_from_orders({x, y}), {a, b, c})

    def test_arc_filters_preserve_groups_wait_and_empty_connector_rules(self):
        class Order:
            def __init__(self, restaurant):
                self.departure_restaurant = restaurant

        rest, other_rest, group, other_group = [object() for _ in range(4)]
        a, b = Order(rest), Order(other_rest)
        courier = object.__new__(Courier)

        def arc(start, end, orders, g=group):
            result = Mock()
            result.departure_location, result.arrival_location = start, end
            result.order_list, result.group = orders, g
            return result

        entr = arc(courier, rest, [])
        wait = arc(rest, rest, [])
        first = arc(rest, group, [a])
        second = arc(rest, group, [b])
        mixed = arc(rest, group, [a, b])
        cross = arc(rest, other_rest, [a])
        foreign = arc(rest, group, [a], other_group)
        with patch.object(Arc, 'arcs', [entr, wait, first, second, mixed, cross, foreign]):
            self.assertEqual(Arc.get_arcs_for_orders([a], group), [entr, first, mixed, cross])
            self.assertEqual(Arc.get_arcs_with_orders([a], group), [entr, first])
            self.assertEqual(Arc.get_arcs_for_orders([], group), [entr])
            self.assertEqual(Arc.get_arcs_with_orders([], group), [])
