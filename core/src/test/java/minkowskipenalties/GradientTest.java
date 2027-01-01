package minkowskipenalties;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.Geometry;

import java.util.ArrayList;
import java.util.List;
import java.util.Random;

class GradientTest {

	/**
	 * Compares with central differences. The penalties have kinks, where the two one-sided slopes
	 * differ and no derivative exists; those coordinates are skipped, and must be rare.
	 */
	private static int[] check(Layout l, String msg) {
		int n = l.dof(), good = 0, kinks = 0;
		double[] x = java.util.Arrays.copyOf(l.x, n), g = new double[n], junk = new double[n];
		double h = 1e-6, f0 = l.evaluate(x, 1, 0, g);
		for (int i = 0; i < n; i++) {
			double x0 = x[i];
			x[i] = x0 + h;
			double fp = l.evaluate(x, 1, 0, junk);
			x[i] = x0 - h;
			double fm = l.evaluate(x, 1, 0, junk);
			x[i] = x0;
			double scale = 1 + Math.abs(g[i]);
			if (Math.abs((fp - f0) / h - (f0 - fm) / h) > 1e-3 * scale) {
				kinks++;
			} else {
				assertEquals((fp - fm) / (2 * h), g[i], 2e-3 * scale, msg + " dof " + i);
				good++;
			}
		}
		return new int[] { good, kinks };
	}

	@Test
	void rigidBodies() {
		int good = 0, kinks = 0;
		for (int seed = 0; seed < 600; seed++) {
			Random r = new Random(seed);
			Layout l = new Layout();
			RigidBody a = l.add(Shape.of(Random2D.any(r, 1, 2, 10)).rounded(r.nextInt(2)), 0, 0);
			RigidBody b = l.add(Shape.of(Random2D.any(r, -1, 1, 6)).rounded(r.nextInt(2)), 6 * r.nextDouble(), 6 * r.nextDouble());
			a.rotated(r.nextDouble()).movable().rotatable().scalable();
			b.scaled(0.5 + r.nextDouble()).movable().rotatable().scalable();
			switch (r.nextInt(3)) {
				case 0 -> l.disjoint(a, b).padding(r.nextInt(3));
				case 1 -> l.tangent(a, b).padding(1);
				default -> l.overlap(a, b).padding(3);
			}
			int[] k = check(l, "seed " + seed);
			good += k[0];
			kinks += k[1];
		}
		assertTrue(good > 3000 && kinks < 0.05 * good, good + " good, " + kinks + " kinks");
	}

	@Test
	void containment() {
		int good = 0, kinks = 0;
		for (int seed = 0; seed < 600; seed++) {
			Random r = new Random(seed);
			Layout l = new Layout();
			// also covers contents that are too big for the container
			RigidBody a = l.add(Random2D.blob(r, 12, 0, 0, 20, 0.5, r.nextBoolean())).movable().rotatable().scalable();
			RigidBody b = l.add(Shape.of(Random2D.any(r, 0, 0, 2 + 14 * r.nextDouble())).rounded(r.nextInt(2)),
					20 * (r.nextDouble() - 0.5), 20 * (r.nextDouble() - 0.5)).movable().rotatable().scalable();
			l.contains(a, b).padding(1);
			int[] k = check(l, "seed " + seed);
			good += k[0];
			kinks += k[1];
		}
		assertTrue(good > 3000 && kinks < 0.05 * good, good + " good, " + kinks + " kinks");
	}

	@Test
	void flexibleAndParametricBodies() {
		int good = 0, kinks = 0;
		for (int seed = 0; seed < 300; seed++) {
			Random r = new Random(seed);
			Layout l = new Layout();
			FlexibleBody a = l.addFlexible(Random2D.blob(r, 8, 0, 0, 10, 0.6, false));
			FlexibleBody b = l.addFlexible(Random2D.curve(r, 6, 2, 1, 15));
			// a triangle given by a centre and two side vectors
			FlexibleBody c = l.addParametric(Shape.polygon(0, 0, 1, 0, 0, 1), new double[] { 1, 2, 6, 1, -2, 7 },
					(t, p) -> new Var[] { p[0], p[1], p[0].add(p[2]), p[1].add(p[3]), p[0].add(p[4]), p[1].add(p[5]) });
			RigidBody box = l.add(Shape.rectangle(18, 16), 0, 0).scalable();
			List<Body> all = new ArrayList<>(List.of(a, b, c));
			l.disjoint(all).padding(0.5);
			l.contains(box, all);
			l.contains(box, b.edges());
			l.disjoint(List.of(a), b.edges()).padding(1);
			l.minimize(Energies.bending(b));
			l.minimize(Energies.equilateral(a));
			l.minimize(Energies.grow(a));
			l.require(Energies.length(b, 40));
			int[] k = check(l, "seed " + seed);
			good += k[0];
			kinks += k[1];
		}
		assertTrue(good > 5000 && kinks < 0.05 * good, good + " good, " + kinks + " kinks");
	}

	@Test
	void diskContainersAndNodeEnergies() {
		Random r = new Random(5);
		Layout l = new Layout();
		RigidBody disk = l.add(Shape.circle(20), 0, 0).movable().scalable();
		List<RigidBody> nodes = new ArrayList<>();
		double[][] features = new double[8][3];
		for (int i = 0; i < 8; i++) {
			Geometry g = Random2D.any(r, 0, 0, 5);
			nodes.add(l.add(Shape.of(g), 30 * (r.nextDouble() - 0.5), 30 * (r.nextDouble() - 0.5)).movable().rotatable());
			for (int k = 0; k < 3; k++) {
				features[i][k] = r.nextDouble();
			}
		}
		int[][] edges = { { 0, 1 }, { 1, 2 }, { 5, 7 } };
		l.contains(disk, nodes);
		l.minimize(Energies.spectral(nodes, edges));
		l.minimize(Energies.repulsion(nodes));
		l.minimize(Energies.springs(nodes, edges, 7));
		l.minimize(Energies.embedding(nodes, features, 0.3, 10));
		l.require(Energies.spread(nodes, 1, 2, 9));
		int[] k = check(l, "nodes");
		assertEquals(0, k[1]);
	}
}
