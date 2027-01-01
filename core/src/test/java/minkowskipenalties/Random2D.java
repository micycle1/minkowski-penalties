package minkowskipenalties;

import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.GeometryFactory;
import org.locationtech.jts.geom.LinearRing;

import java.util.Random;

/** Random test geometry. */
final class Random2D {

	static final GeometryFactory GF = new GeometryFactory();

	private Random2D() {
	}

	static Geometry blob(Random r, int n, double cx, double cy, double radius, double spikiness, boolean hole) {
		LinearRing shell = ring(r, n, cx, cy, radius, spikiness);
		if (!hole) {
			return GF.createPolygon(shell);
		}
		LinearRing h = ring(r, 5, cx, cy, radius * (1 - spikiness) * 0.8, 0.3);
		return GF.createPolygon(shell, new LinearRing[] { h });
	}

	private static LinearRing ring(Random r, int n, double cx, double cy, double radius, double spikiness) {
		Coordinate[] c = new Coordinate[n + 1];
		for (int i = 0; i < n; i++) {
			double a = 2 * Math.PI * (i + 0.7 * r.nextDouble()) / n, d = radius * (1 - spikiness * r.nextDouble());
			c[i] = new Coordinate(cx + d * Math.cos(a), cy + d * Math.sin(a));
		}
		c[n] = c[0].copy();
		return GF.createLinearRing(c);
	}

	static Geometry curve(Random r, int n, double cx, double cy, double size) {
		Coordinate[] c = new Coordinate[n];
		for (int i = 0; i < n; i++) {
			c[i] = new Coordinate(cx + size * (r.nextDouble() - 0.5), cy + size * (r.nextDouble() - 0.5));
		}
		return GF.createLineString(c);
	}

	/** A random polygon, holed polygon, convex polygon, multipolygon, curve or point. */
	static Geometry any(Random r, double cx, double cy, double size) {
		return switch (r.nextInt(6)) {
			case 0 -> blob(r, 5 + r.nextInt(12), cx, cy, size, 0.7, false);
			case 1 -> blob(r, 6 + r.nextInt(8), cx, cy, size, 0.4, true);
			case 2 -> blob(r, 5 + r.nextInt(12), cx, cy, size, 0.7, false).convexHull();
			case 3 -> GF.createMultiPolygon(new org.locationtech.jts.geom.Polygon[] {
					(org.locationtech.jts.geom.Polygon) blob(r, 7, cx - size / 2, cy, size * 0.45, 0.6, false),
					(org.locationtech.jts.geom.Polygon) blob(r, 7, cx + size / 2, cy, size * 0.45, 0.6, false) });
			case 4 -> curve(r, 2 + r.nextInt(5), cx, cy, 2 * size);
			default -> GF.createPoint(new Coordinate(cx, cy));
		};
	}
}
