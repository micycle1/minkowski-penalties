package minkowskipenalties;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertTrue;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.Geometry;

import java.util.ArrayList;
import java.util.List;
import java.util.Random;

/** Solves small problems, and has JTS rather than this library judge the outcome. */
class LayoutTest {

	@Test
	void packsNonconvexShapesFromATangle() {
		for (int seed = 0; seed < 5; seed++) {
			Random r = new Random(seed);
			Geometry region = Shape.circle(100).toGeometry();
			Layout l = new Layout();
			RigidBody container = l.add(region);
			List<RigidBody> bodies = new ArrayList<>();
			for (int i = 0; i < 25; i++) {
				bodies.add(l.add(Random2D.blob(r, 9, 0, 0, 18, 0.6, false)).movable().rotatable());
			}
			l.scatter(bodies, region, r);
			l.disjoint(bodies).padding(1);
			l.contains(container, bodies);
			Solver.Result result = l.solve();
			assertTrue(result.feasible(), "seed " + seed + ": " + result);
			for (int i = 0; i < bodies.size(); i++) {
				Geometry a = bodies.get(i).geometry();
				assertTrue(region.contains(a));
				for (int j = 0; j < i; j++) {
					assertTrue(a.distance(bodies.get(j).geometry()) >= 1);
				}
			}
		}
	}

	@Test
	void tangentAndOverlapAndInscribed() {
		Layout l = new Layout();
		RigidBody a = l.add(Shape.regularPolygon(5, 10), 0, 0);
		RigidBody b = l.add(Shape.rectangle(4, 9), 40, 5).movable().rotatable();
		RigidBody c = l.add(Shape.circle(3), -30, 5).movable();
		RigidBody box = l.add(Shape.rectangle(200, 200), 0, 0);
		RigidBody d = l.add(Shape.regularPolygon(3, 10), 20, 50).movable();
		l.tangent(a, b);
		l.overlap(a, c).padding(1);
		l.inscribed(box, d);
		assertTrue(l.solve().feasible());
		assertEquals(0, a.geometry().distance(b.geometry()), 2e-3);
		assertTrue(a.geometry().intersection(b.geometry()).getArea() < 1e-2);
		assertTrue(a.geometry().intersects(c.geometry()));
		assertEquals(0, box.geometry().getBoundary().distance(d.geometry()), 2e-3);
	}

	@Test
	void openCurvesDoNotCross() {
		Layout l = new Layout();
		Random r = new Random(3);
		Geometry region = Shape.rectangle(100, 100).toGeometry();
		RigidBody box = l.add(region);
		List<RigidBody> sticks = new ArrayList<>();
		for (int i = 0; i < 40; i++) {
			sticks.add(l.add(Shape.segment(30), 0, 0).movable().rotatable());
		}
		l.scatter(sticks, region, r);
		l.disjoint(sticks).padding(1);
		l.contains(box, sticks);
		assertTrue(l.solve().feasible());
		for (int i = 0; i < 40; i++) {
			for (int j = 0; j < i; j++) {
				assertFalse(sticks.get(i).geometry().intersects(sticks.get(j).geometry()));
			}
		}
	}

	@Test
	void impossibleProblemSaysSo() {
		Layout l = new Layout();
		RigidBody box = l.add(Shape.rectangle(10, 10), 0, 0);
		List<RigidBody> s = List.of(l.add(Shape.rectangle(8, 8), 0, 0).movable(), l.add(Shape.rectangle(8, 8), 1, 1).movable());
		l.contains(box, s);
		l.disjoint(s);
		Solver.Result r = l.solve();
		assertFalse(r.feasible());
		assertTrue(r.maxViolation() > 1);
		assertFalse(l.violations(1e-3).isEmpty());
	}

	@Test
	void energyIsMinimisedUpToTheConstraint() {
		Layout l = new Layout();
		RigidBody a = l.add(Shape.circle(5), 0, 0);
		RigidBody b = l.add(Shape.circle(3), 30, 40).movable();
		l.disjoint(a, b).padding(2);
		l.minimize(t -> t.get(b.x()).square().add(t.get(b.y()).square()));
		l.solve();
		assertEquals(10, Math.hypot(b.x().get(), b.y().get()), 0.02);
	}

	@Test
	void steppingFollowsEdits() {
		Layout l = new Layout();
		RigidBody mouse = l.add(Shape.circle(10), 100, 0);
		RigidBody b = l.add(Shape.rectangle(8, 8), 0, 0).movable();
		l.disjoint(mouse, b);
		Solver s = l.solver();
		while (!s.step(5)) {
			// settle
		}
		assertEquals(0, b.x().get(), 1e-12);
		mouse.at(5, 0);
		while (!s.step(5)) {
			// settle
		}
		assertTrue(s.result().feasible());
		assertTrue(mouse.geometry().distance(b.geometry()) >= 0);
		assertTrue(l.violations(0).isEmpty());
	}

	@Test
	void reproducible() {
		double[][] runs = new double[2][];
		for (int k = 0; k < 2; k++) {
			Layout l = new Layout();
			List<RigidBody> s = new ArrayList<>();
			Random r = new Random(9);
			for (int i = 0; i < 30; i++) {
				s.add(l.add(Random2D.blob(r, 7, 0, 0, 10, 0.5, false)).movable().rotatable());
			}
			l.scatter(s, Shape.circle(40).toGeometry(), r);
			l.disjoint(s);
			l.solve();
			runs[k] = java.util.Arrays.copyOf(l.x, l.dof());
		}
		org.junit.jupiter.api.Assertions.assertArrayEquals(runs[0], runs[1]);
	}

	@Test
	void pinnedBodiesStayPut() {
		Layout l = new Layout();
		RigidBody a = l.add(Shape.circle(5), 0, 0).movable().pinned(true);
		RigidBody b = l.add(Shape.rectangle(5, 5), 1, 0).movable().rotatable();
		l.disjoint(a, b);
		assertTrue(l.solve().feasible());
		assertEquals(0, a.x().get());
		assertEquals(0, a.geometry().intersection(b.geometry()).getArea());
	}

	@Test
	void flexibleShapesFillALetterWithoutOverlap() {
		java.awt.Font font = new java.awt.Font("SansSerif", java.awt.Font.BOLD, 300);
		Geometry region = Glyphs.text("R", font, 1);
		Layout l = new Layout();
		RigidBody letter = l.add(region);
		Random r = new Random(1);
		List<FlexibleBody> tris = new ArrayList<>();
		for (int i = 0; i < 30; i++) {
			double x = 200 * r.nextDouble(), y = -200 * r.nextDouble();
			FlexibleBody t = l.addFlexible(Shape.polygon(x, y, x + 30, y, x, y + 30));
			tris.add(t);
			l.minimize(Energies.grow(t));
			l.minimize(Energies.scaled(0.004, Energies.equilateral(t)));
		}
		l.disjoint(tris);
		l.contains(letter, tris);
		assertTrue(l.solve().feasible());
		double area = 0;
		for (int i = 0; i < tris.size(); i++) {
			Geometry t = tris.get(i).geometry();
			assertTrue(region.contains(t));
			area += t.getArea();
			for (int j = 0; j < i; j++) {
				assertFalse(t.intersects(tris.get(j).geometry()));
			}
		}
		assertTrue(area > 0.6 * region.getArea(), "coverage " + area / region.getArea());
	}

	@Test
	void curveEdgesKeepAFlexibleCurveInsideAndClear() {
		Geometry region = Shape.regularPolygon(5, 100).toGeometry();
		Layout l = new Layout();
		RigidBody box = l.add(Shape.of(region), 0, 0), stone = l.add(Shape.circle(25), 5, 5);
		double[] v = new double[60];
		for (int i = 0; i < 30; i++) {
			v[2 * i] = 10 * i - 150;
			v[2 * i + 1] = 5 * Math.sin(i);
		}
		FlexibleBody curve = l.addFlexible(Shape.path(v).rounded(1));
		l.minimize(Energies.scaled(100, Energies.bending(curve)));
		l.minimize(Energies.scaled(0.01, Energies.length(curve, 200)));
		l.contains(box, curve.edges());
		l.disjoint(curve.edges(), List.of(stone)).padding(2);
		assertTrue(l.solve().feasible());
		assertTrue(region.contains(curve.geometry()));
		assertTrue(curve.geometry().distance(stone.geometry()) >= 2);
	}

	/** The first trial step of the line search here asks for a scale of e^1000 or so. */
	@Test
	void survivesOverflowInLineSearch() {
		Layout l = new Layout();
		RigidBody box = l.add(Shape.rectangle(100, 100), 0, 0);
		List<RigidBody> s = new ArrayList<>();
		for (int i = 0; i < 6; i++) {
			RigidBody b = l.add(Shape.regularPolygon(4, 2), i, i).movable().rotatable().scalable();
			s.add(b);
			l.minimize(t -> t.get(b.logScale()).neg().mul(1000));
		}
		l.disjoint(s);
		l.contains(box, s);
		assertTrue(l.solve().feasible());
		s.forEach(b -> assertTrue(b.scale() > 1));
	}

	@Test
	void diskContainerNeedNotBeCentredOnItsPivot() {
		Layout l = new Layout();
		Shape offCentre = Shape.of(Random2D.GF.createPoint(new org.locationtech.jts.geom.Coordinate(30, 0))).rounded(10);
		RigidBody disk = l.add(offCentre, 100, 0).rotated(Math.PI / 2); // so centred on (100,30)
		RigidBody b = l.add(Shape.rectangle(4, 4), 0, 0).movable();
		l.contains(disk, b);
		assertTrue(l.solve().feasible());
		assertTrue(disk.geometry().buffer(0.1).contains(b.geometry()));
	}

	@Test
	void removingABodyRemovesItsEdges() {
		Layout l = new Layout();
		FlexibleBody curve = l.addFlexible(Shape.path(0, 0, 10, 0, 20, 5));
		RigidBody b = l.add(Shape.circle(5), 10, 2);
		l.disjoint(curve.edges(), List.of(b));
		assertEquals(2, l.bodies().size());
		assertFalse(l.violations(0).isEmpty());
		l.remove(curve);
		assertTrue(l.violations(0).isEmpty());
	}

	@Test
	void unmeetableRequirementEnds() {
		Layout l = new Layout();
		Param p = l.param(3);
		l.require(t -> t.get(p).square().add(1));
		assertFalse(l.solve().feasible());
	}
}
