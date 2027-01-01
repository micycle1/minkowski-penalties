package minkowskipenalties;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.util.AffineTransformation;
import org.locationtech.jts.io.WKTReader;

import java.awt.geom.Path2D;
import java.util.Random;

class ShapeTest {

	@Test
	void rejectsInvalidPolygons() throws Exception {
		// what FontGlyphReader makes of a letter with a counter in an OpenType/CFF font
		Geometry g = new WKTReader().read("MULTIPOLYGON(((0 0,9 0,9 9,0 9,0 0)),((3 3,6 3,6 6,3 6,3 3)))");
		assertThrows(IllegalArgumentException.class, () -> Shape.of(g));
	}

	@Test
	void roundTripsGeometry() {
		for (int seed = 0; seed < 100; seed++) {
			Geometry g = Random2D.any(new Random(seed), 3, 4, 5);
			assertTrue(g.equalsTopo(Shape.of(g).toGeometry()));
			assertTrue(g.equalsExact(new Layout().add(g).geometry(), 1e-9));
		}
	}

	@Test
	void transformPlacesArtworkWhereTheBodyIs() {
		Geometry g = Random2D.blob(new Random(1), 9, 0, 0, 5, 0.5, true);
		RigidBody b = new Layout().add(Shape.of(g), 7, 8).rotated(1).scaled(2);
		AffineTransformation t = new AffineTransformation().rotate(1).scale(2, 2).translate(7, 8);
		assertTrue(t.transform(g).equalsExact(b.geometry(), 1e-9));
		assertEquals(new Coordinate(7, 8), b.transform().transform(new Coordinate(0, 0), new Coordinate()));
	}

	@Test
	void glyphHolesSurviveEitherWindingDirection() {
		for (boolean reverse : new boolean[] { false, true }) {
			Path2D p = new Path2D.Double(Path2D.WIND_NON_ZERO);
			square(p, 0, 9, reverse);
			square(p, 3, 6, !reverse);
			assertEquals(72, Glyphs.shape(p, 0.1).getArea(), 1e-9);
		}
	}

	private static void square(Path2D p, double a, double b, boolean reverse) {
		p.moveTo(a, a);
		p.lineTo(reverse ? a : b, reverse ? b : a);
		p.lineTo(b, b);
		p.lineTo(reverse ? b : a, reverse ? a : b);
		p.closePath();
	}
}
