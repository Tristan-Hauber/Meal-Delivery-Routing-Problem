import tempfile
import unittest
from pathlib import Path

from tiny_route_oracle import solve


class TinyRouteOracleTest(unittest.TestCase):
    def test_public_sample(self):
        instance = (Path(__file__).parent / 'MealDeliveryRoutingGithub' /
                    'public_instances' / '0o50t75s1p100')
        for n in (1, 4, 6, 8, 10):
            with self.subTest(orders=n):
                cost, routes, unserved = solve(instance, range(1, n+1))
                self.assertEqual(cost, 360 * 60)
                self.assertEqual(unserved, [])
                self.assertEqual(sorted(o for _, r in routes for b in r for o in b),
                                 list(range(1, n+1)))

    def test_batch_on_shift_boundary_and_missed_delivery_penalty(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            fixtures = {
                'instance_parameters': 'parameters\n1\t4\t4\t18\t18\t10\t15\n',
                'couriers': 'id\tx\ty\ton\toff\nc1\t0\t0\t0\t10\n',
                'restaurants': 'id\tx\ty\nr1\t0\t0\n',
                'orders': 'id\tx\ty\tplaced\trestaurant\tready\n' +
                          ''.join(f'o{i}\t0\t0\t0\tr1\t10\n' for i in range(1, 4)),
            }
            for name, fixture in fixtures.items():
                (root / (name + '.txt')).write_text(fixture)
            cost, routes, unserved = solve(root, (1, 2, 3), (1,))
            self.assertEqual(cost, 10020 * 60)
            self.assertEqual(len(routes[0][1]), 1)
            self.assertEqual(len(routes[0][1][0]), 2)
            self.assertEqual(len(unserved), 1)
            cost, routes, unserved = solve(root, (1, 2, 3), (1,), penalty=1)
            self.assertEqual(cost, 330)  # $2.50 guarantee + 3*$1
            self.assertEqual(unserved, [1, 2, 3])

    def test_rejects_duplicate_ids(self):
        instance = (Path(__file__).parent / 'MealDeliveryRoutingGithub' /
                    'public_instances' / '0o50t75s1p100')
        with self.assertRaises(ValueError):
            solve(instance, (1, 1))


if __name__ == '__main__':
    unittest.main()
