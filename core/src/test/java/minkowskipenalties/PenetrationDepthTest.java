package minkowskipenalties;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.util.AffineTransformation;
import org.locationtech.jts.io.WKTReader;
import org.locationtech.jts.math.Vector2D;

import java.util.Random;

/**
 * The convolution is checked against sums built by JTS from triangles and overlay, which share no
 * code with it, and against the closed forms of the paper's appendix.
 */
class PenetrationDepthTest {

	private static final Geometry ORIGIN = Random2D.GF.createPoint(new Coordinate(0, 0));

	private static Geometry wkt(String s) {
		try {
			return new WKTReader().read(s);
		} catch (Exception e) {
			throw new IllegalArgumentException(e);
		}
	}

	private static double signedDistanceFromOrigin(Geometry region) {
		// a sum can have parts of mixed dimension
		for (int i = 0; i < region.getNumGeometries(); i++) {
			Geometry part = region.getGeometryN(i);
			if (part.getDimension() == 2 && part.contains(ORIGIN)) {
				return -part.getBoundary().distance(ORIGIN);
			}
		}
		return region.distance(ORIGIN);
	}

	@Test
	void matchesExplicitMinkowskiDifference() {
		int overlapping = 0;
		for (int seed = 0; seed < 4000; seed++) {
			Random r = new Random(seed);
			Geometry a = Random2D.any(r, 0, 0, 10);
			Geometry b = Random2D.any(r, 14 * (r.nextDouble() - 0.5), 14 * (r.nextDouble() - 0.5), 1 + 9 * r.nextDouble());
			Geometry c = Minkowski.difference(a, b);
			double expected = signedDistanceFromOrigin(c);
			assertEquals(expected, Minkowski.penetrationDepth(a, b), 1e-6, "seed " + seed + "\n" + a + "\n" + b);
			if (expected < 0) {
				overlapping++;
			}
		}
		assertTrue(overlapping > 1500, "test should mostly exercise overlaps: " + overlapping);
	}

	@Test
	void containmentMatchesInnerFit() {
		int outside = 0, inside = 0, tooBig = 0;
		for (int seed = 0; seed < 3000; seed++) {
			Random r = new Random(seed);
			Geometry a = Random2D.blob(r, 6 + r.nextInt(14), 0, 0, 20, 0.5, r.nextInt(3) == 0);
			Geometry b = Random2D.any(r, 30 * (r.nextDouble() - 0.5), 30 * (r.nextDouble() - 0.5), 1 + 14 * r.nextDouble());
			Geometry fit = Minkowski.innerFit(a, b);
			double actual = Minkowski.containmentDepth(a, b);
			String msg = "seed " + seed + "\n" + a + "\n" + b;
			if (fit.getArea() < 1e-6) {
				tooBig++;
				assertTrue(actual < 0, msg);
				continue;
			}
			double d = fit.getBoundary().distance(ORIGIN);
			boolean ok = fit.contains(ORIGIN);
			assertEquals(ok ? d : -d, actual, 1e-6, msg);
			if (ok) {
				inside++;
			} else {
				outside++;
			}
		}
		assertTrue(inside > 200 && outside > 800 && tooBig > 200, inside + " " + outside + " " + tooBig);
	}

	@Test
	void separatingTranslationResolvesOverlapExactly() {
		for (int seed = 0; seed < 1000; seed++) {
			Random r = new Random(seed);
			Geometry a = Random2D.any(r, 0, 0, 10), b = Random2D.any(r, 3, 2, 5);
			Vector2D v = Minkowski.separate(a, b);
			Geometry moved = AffineTransformation.translationInstance(v.getX(), v.getY()).transform(b);
			assertEquals(0, Math.min(0, Minkowski.penetrationDepth(a, moved)), 1e-6, "seed " + seed);
		}
	}

	@Test
	void circlesMatchClosedForm() {
		Random r = new Random(1);
		for (int i = 0; i < 200; i++) {
			double ra = r.nextDouble() * 5, rb = r.nextDouble() * 5, x = r.nextDouble() * 10, y = r.nextDouble() * 10;
			Layout l = new Layout();
			l.disjoint(l.add(Shape.circle(ra), 0, 0), l.add(Shape.circle(rb), x, y));
			double phi = Math.hypot(x, y) - ra - rb;
			double got = l.violations(0).stream().mapToDouble(Constraint.Violation::amount).sum();
			assertEquals(Math.max(0, -phi), got, 1e-12);
		}
	}

	@Test
	void rectanglesMatchClosedForm() {
		Random r = new Random(2);
		for (int i = 0; i < 500; i++) {
			double wa = 1 + r.nextInt(9), ha = 1 + r.nextInt(9), wb = 1 + r.nextInt(9), hb = 1 + r.nextInt(9);
			double x = r.nextInt(12), y = r.nextInt(12);
			Geometry a = Shape.rectangle(wa, ha).toGeometry();
			Geometry b = Shape.rectangle(wb, hb).translated(x, y).toGeometry();
			// Appendix A.2, with half extents (the supplement as printed omits the halving)
			double dx = x - (wa + wb) / 2, dy = y - (ha + hb) / 2;
			double phi = Math.hypot(Math.max(dx, 0), Math.max(dy, 0)) + Math.min(Math.max(dx, dy), 0);
			assertEquals(phi, Minkowski.penetrationDepth(a, b), 1e-9);
		}
	}

	@Test
	void convexInteriorMatchesHalfplaneTrick() {
		for (int seed = 0; seed < 500; seed++) {
			Random r = new Random(seed);
			Geometry a = Random2D.blob(r, 9, 0, 0, 10, 0.5, false).convexHull();
			Geometry b = Random2D.blob(r, 7, 4, 3, 8, 0.5, false).convexHull();
			double phi = Math.max(halfplanes(a, b), halfplanes(b, a));
			if (phi < 0) {
				assertEquals(phi, Minkowski.penetrationDepth(a, b), 1e-9);
			}
		}
	}

	/** Appendix B: greatest separation of b from a along the normals of a. */
	private static double halfplanes(Geometry a, Geometry b) {
		Coordinate[] c = a.getCoordinates(), d = b.getCoordinates();
		double best = Double.NEGATIVE_INFINITY;
		Coordinate m = a.getCentroid().getCoordinate();
		for (int i = 0; i + 1 < c.length; i++) {
			double nx = c[i + 1].y - c[i].y, ny = c[i].x - c[i + 1].x, l = Math.hypot(nx, ny);
			if ((m.x - c[i].x) * nx + (m.y - c[i].y) * ny > 0) {
				l = -l;
			}
			double min = Double.POSITIVE_INFINITY;
			for (Coordinate p : d) {
				min = Math.min(min, ((p.x - c[i].x) * nx + (p.y - c[i].y) * ny) / l);
			}
			best = Math.max(best, min);
		}
		return best;
	}

	/** Axis-aligned shapes give collinear and coincident convolution segments everywhere. */
	@Test
	void degenerateGridAlignedShapes() {
		String[] shapes = { "POLYGON((0 0,4 0,4 1,1 1,1 3,4 3,4 4,0 4,0 0))", // C
				"POLYGON((0 0,4 0,4 4,3 4,3 1,1 1,1 4,0 4,0 0))", // U
				"POLYGON((0 0,3 0,3 1,2 1,2 4,1 4,1 1,0 1,0 0))", // T
				"POLYGON((0 0,4 0,4 4,0 4,0 0),(1 1,3 1,3 3,1 3,1 1))", // O
				"POLYGON((0 0,1 0,1 1,0 1,0 0))", "LINESTRING(0 0,3 0,3 2)", "LINESTRING(0 0,2 0)", "POINT(0 0)",
				"MULTIPOLYGON(((0 0,1 0,1 1,0 1,0 0)),((2 2,3 2,3 3,2 3,2 2)))" };
		for (String s : shapes) {
			for (String u : shapes) {
				Geometry a = wkt(s);
				for (double x = -5; x <= 5; x += 0.5) {
					for (double y = -5; y <= 5; y += 0.5) {
						Geometry b = AffineTransformation.translationInstance(x, y).transform(wkt(u));
						double expected = signedDistanceFromOrigin(Minkowski.difference(a, b));
						assertEquals(expected, Minkowski.penetrationDepth(a, b), 1e-6, a + "\n" + b);
					}
				}
			}
		}
	}

	/** Two crossing bars, and nesting: the cases where overlap area and corner tests fail (§1, §5.1). */
	@Test
	void crossAndNestedConfigurationsHaveGradients() {
		Geometry wide = Shape.rectangle(10, 2).toGeometry(), tall = Shape.rectangle(2, 10).toGeometry();
		assertEquals(-6, Minkowski.penetrationDepth(wide, tall), 1e-9);
		assertEquals(6, Minkowski.separate(wide, tall).length(), 1e-9);
		Geometry big = Shape.rectangle(10, 10).toGeometry(), small = Shape.rectangle(1, 1).toGeometry();
		assertEquals(-5.5, Minkowski.penetrationDepth(big, small), 1e-9);
	}

	@Test
	void farFromOriginKeepsPrecision() {
		Geometry a = Shape.regularPolygon(5, 10).translated(5e6, 6e6).toGeometry();
		Geometry b = Shape.regularPolygon(7, 8).translated(5e6 + 3, 6e6 + 1).toGeometry();
		Geometry a0 = Shape.regularPolygon(5, 10).toGeometry(), b0 = Shape.regularPolygon(7, 8).translated(3, 1).toGeometry();
		assertEquals(Minkowski.penetrationDepth(a0, b0), Minkowski.penetrationDepth(a, b), 1e-7);
	}
}
