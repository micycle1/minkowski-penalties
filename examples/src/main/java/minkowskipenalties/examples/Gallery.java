package minkowskipenalties.examples;

import static minkowskipenalties.examples.Canvas.INK;
import static minkowskipenalties.examples.Canvas.REGION;
import static minkowskipenalties.examples.Canvas.alpha;
import static minkowskipenalties.examples.Canvas.palette;
import static minkowskipenalties.examples.Siggraph.FONT;
import static minkowskipenalties.examples.Siggraph.report;

import minkowskipenalties.Body;
import minkowskipenalties.Energies;
import minkowskipenalties.FlexibleBody;
import minkowskipenalties.Layout;
import minkowskipenalties.Param;
import minkowskipenalties.RigidBody;
import minkowskipenalties.Shape;
import minkowskipenalties.Solver;
import minkowskipenalties.Var;

import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Envelope;
import org.locationtech.jts.geom.Geometry;

import java.awt.Color;
import java.awt.Font;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Random;

/** Further applications from the paper. Run with a figure's name, or none for all of them. */
public final class Gallery {

	private Gallery() {
	}

	public static void main(String[] args) {
		List<String> want = List.of(args);
		run(want, "tangent", Gallery::tangent);
		run(want, "overfull", Gallery::overfull);
		run(want, "squares", Gallery::squares);
		run(want, "fonts", Gallery::fonts);
		run(want, "cell", Gallery::cell);
		run(want, "seeds", Gallery::seeds);
		run(want, "flatten", Gallery::flatten);
	}

	private static void run(List<String> want, String name, Runnable r) {
		if (want.isEmpty() || want.contains(name)) {
			Siggraph.startClock();
			r.run();
		}
	}

	/** Figure 14: letters touching an S from outside, and from inside, and from inside with a gap. */
	static void tangent() {
		Canvas c = new Canvas(1140, 400, Canvas.CREAM);
		for (int k = 0; k < 3; k++) {
			Random r = new Random(k);
			Geometry region = Canvas.text("S", FONT, 290, 70 + 370 * k, 55);
			Layout l = new Layout();
			RigidBody s = l.add(region);
			List<RigidBody> glyphs = new ArrayList<>();
			for (int i = 0; i < 52; i++) {
				String ch = String.valueOf((char) ('A' + r.nextInt(26)));
				glyphs.add(l.add(Canvas.text(ch, FONT, 18, 0, 0)).movable().rotatable());
			}
			l.scatter(glyphs, region.buffer(k == 0 ? 20 : 0), r);
			for (RigidBody g : glyphs) {
				if (k == 0) {
					l.tangent(s, g);
				} else {
					l.inscribed(s, g).padding(k == 1 ? 0 : 5);
				}
			}
			l.disjoint(glyphs).padding(k == 2 ? 4 : 1);
			report("tangent " + k, l.solve());
			c.fill(region, REGION);
			glyphs.forEach(b -> c.fill(b.geometry(), palette(r)).stroke(b.geometry(), INK, 0.8));
		}
		c.save("tangent");
	}

	/** Figure 9: when there are too many letters to fit, the overlap spreads itself evenly. */
	static void overfull() {
		Canvas c = new Canvas(1480, 400, Canvas.CREAM);
		int[] counts = { 80, 130, 190, 260 };
		for (int k = 0; k < 4; k++) {
			Random r = new Random(k);
			Geometry region = Canvas.text("S", FONT, 290, 50 + 365 * k, 55);
			Layout l = new Layout();
			RigidBody s = l.add(region);
			List<RigidBody> glyphs = new ArrayList<>();
			for (int i = 0; i < counts[k]; i++) {
				String ch = String.valueOf((char) ('A' + r.nextInt(26)));
				glyphs.add(l.add(Canvas.text(ch, FONT, 18, 0, 0)).movable().rotatable());
			}
			l.scatter(glyphs, region, r);
			l.disjoint(glyphs).padding(1);
			l.contains(s, glyphs);
			report(counts[k] + " letters", l.solver(Solver.Settings.DEFAULT.withPatience(4)).run());
			c.fill(region, REGION);
			glyphs.forEach(b -> c.fill(b.geometry(), alpha(palette(r), 210)).stroke(b.geometry(), INK, 0.7));
		}
		c.save("overfull");
	}

	/** Figure 13: 17 unit squares in the smallest possible square (best known side: 4.6756). */
	static void squares() {
		double unit = 60, bestSide = Double.POSITIVE_INFINITY;
		Canvas best = null;
		int feasible = 0;
		Solver.Settings settings = Solver.Settings.DEFAULT.withInitialStiffness(0.01).withGrowth(3).withMaxStages(14).withPatience(4);
		for (int seed = 0; seed < 200; seed++) {
			Random r = new Random(seed);
			Layout l = new Layout();
			// a square container with one parameter, its side
			FlexibleBody box = l.addParametric(Shape.rectangle(1, 1), new double[] { 5 * unit }, (t, q) -> {
				Var a = q[0].mul(0.5), b = q[0].mul(-0.5);
				return new Var[] { b, b, a, b, a, a, b, a };
			});
			List<RigidBody> sq = new ArrayList<>();
			for (int i = 0; i < 17; i++) {
				sq.add(l.add(Shape.rectangle(unit, unit), 0, 0).movable().rotatable());
			}
			l.scatter(sq, Shape.rectangle(3 * unit, 3 * unit).toGeometry(), r);
			l.disjoint(sq);
			l.contains(box, sq);
			l.minimize(t -> t.get(box.param(0)));
			Solver.Result res = l.solver(settings).run();
			double side = box.param(0).get() / unit;
			feasible += res.feasible() ? 1 : 0;
			if (res.feasible() && side < bestSide) {
				bestSide = side;
				double m = side * unit / 2 + 20;
				best = new Canvas(2 * m, 2 * m, Canvas.CREAM);
				best.g.translate(m, m);
				best.fill(box.geometry(), REGION).stroke(box.geometry(), INK, 1.5);
				for (RigidBody b : sq) {
					best.fill(b.geometry(), palette(r)).stroke(b.geometry(), INK, 1);
				}
			}
		}
		System.out.printf("17 squares     best side %.4f (best known 4.6756; paper 4.75), %d of 200 starts feasible%n", bestSide, feasible);
		if (best != null) {
			best.save("squares");
		}
	}

	/** Figure 8, right: similar fonts sit close together, but no name overlaps another. */
	static void fonts() {
		Random r = new Random(1);
		Canvas c = new Canvas(560, 560, new Color(0xE3FCE4));
		String text = "Hamburgefonstiv";
		List<Geometry> labels = new ArrayList<>();
		List<double[]> features = new ArrayList<>();
		for (String name : java.awt.GraphicsEnvironment.getLocalGraphicsEnvironment().getAvailableFontFamilyNames()) {
			for (int style : new int[] { Font.PLAIN, Font.BOLD }) {
				Font f = new Font(name, style, 1);
				if (labels.size() >= 44 || f.canDisplayUpTo(name + text) >= 0) {
					continue;
				}
				// crude typographic features: weight, width, x-height, slab-ness
				Geometry sample = Canvas.text(text, f, 100, 0, 0), h = Canvas.text("H", f, 100, 0, 0);
				Geometry i = Canvas.text("I", f, 100, 0, 0), x = Canvas.text("x", f, 100, 0, 0);
				double width = sample.getEnvelopeInternal().getWidth();
				features.add(new double[] { 3 * sample.getArea() / (width * 100), width / 900, x.getEnvelopeInternal().getHeight() / 100,
						i.getEnvelopeInternal().getWidth() / h.getEnvelopeInternal().getWidth() });
				labels.add(Canvas.text(name, f, 7 + 7 * r.nextDouble(), 0, 0));
			}
		}
		Layout l = new Layout();
		RigidBody frame = l.add(Shape.rectangle(550, 550), 280, 280);
		RigidBody disk = l.add(Shape.circle(75), 280, 280);
		List<RigidBody> bodies = new ArrayList<>();
		for (Geometry g : labels) {
			Envelope e = g.getEnvelopeInternal();
			bodies.add(l.add(Shape.rectangle(e.getWidth(), e.getHeight()), 280 + 60 * r.nextGaussian(), 280 + 60 * r.nextGaussian())
					.movable());
		}
		l.minimize(Energies.scaled(2, Energies.embedding(bodies, features.toArray(new double[0][]), 0.06, 70)));
		l.disjoint(bodies).padding(5);
		l.disjoint(List.of(disk), bodies).padding(6);
		l.contains(frame, bodies);
		report("fonts", l.solve());
		c.fill(disk.geometry(), INK);
		Geometry note = Canvas.text("no overlap", FONT, 12, 0, 0);
		c.fill(centred(note, 280, 280), Color.WHITE);
		for (int i = 0; i < labels.size(); i++) {
			RigidBody b = bodies.get(i);
			c.fill(centred(labels.get(i), b.x().get(), b.y().get()), palette(Math.min(1, features.get(i)[0] / 1.5)));
		}
		c.save("fonts");
	}

	private static Geometry centred(Geometry g, double x, double y) {
		Envelope e = g.getEnvelopeInternal();
		return org.locationtech.jts.geom.util.AffineTransformation.translationInstance(x - e.centre().x, y - e.centre().y).transform(g);
	}

	/** Figure 6: strongly nonconvex organelles, drawn as thick curves, packed in a changing cell. */
	static void cell() {
		Canvas c = new Canvas(1640, 440, Color.WHITE);
		Color[] fills = { new Color(0xE9A23B), new Color(0x8FA8E8), new Color(0xE8736B), new Color(0x7CC08A), new Color(0x9B6BD0) };
		for (int k = 0; k < 4; k++) {
			double cx = 210 + 405 * k, cy = 220, pinch = 0.13 * k;
			Coordinate[] m = new Coordinate[73];
			for (int i = 0; i < 72; i++) {
				double a = 2 * Math.PI * i / 72;
				double d = 185 * (1 - pinch * (0.5 + 0.5 * Math.cos(5 * a + 1)) - 0.03 * k * Math.sin(3 * a));
				m[i] = new Coordinate(cx + d * Math.cos(a), cy + d * Math.sin(a));
			}
			m[72] = m[0].copy();
			Geometry membrane = Canvas.GF.createPolygon(m);
			Random r = new Random(4);
			Layout l = new Layout();
			RigidBody wall = l.add(membrane);
			List<RigidBody> parts = new ArrayList<>();
			List<Color> colours = new ArrayList<>();
			RigidBody nucleus = l.add(Shape.circle(48), cx, cy).movable();
			parts.add(nucleus);
			colours.add(fills[4]);
			for (int i = 0; i < 46; i++) {
				int kind = i % 4;
				parts.add(l.add(organelle(kind, r), 0, 0).movable().rotatable());
				colours.add(fills[kind]);
			}
			l.scatter(parts.subList(1, parts.size()), membrane, r);
			l.disjoint(parts).padding(3);
			l.contains(wall, parts).padding(7);
			report("cell " + k, l.solve());
			c.fill(membrane, new Color(0xFCEBCB)).stroke(membrane, new Color(0xE3A64A), 6);
			for (int i = 0; i < parts.size(); i++) {
				Geometry g = parts.get(i).geometry();
				c.fill(g, colours.get(i)).stroke(g, colours.get(i).darker(), 1.4);
			}
		}
		c.save("cell");
	}

	private static Shape organelle(int kind, Random r) {
		int n = kind == 3 ? 2 : 13;
		double[] v = new double[2 * n];
		double s = 0.8 + 0.5 * r.nextDouble();
		for (int i = 0; i < n; i++) {
			double t = i / (n - 1.0);
			switch (kind) {
				case 0 -> { // bean
					v[2 * i] = 17 * s * Math.cos(Math.PI * t);
					v[2 * i + 1] = 13 * s * Math.sin(Math.PI * t);
				}
				case 1 -> { // S
					v[2 * i] = 34 * s * (t - 0.5);
					v[2 * i + 1] = 14 * s * Math.sin(2 * Math.PI * t);
				}
				case 2 -> { // spiral
					double a = 5.2 * t, d = 4 + 15 * s * t;
					v[2 * i] = d * Math.cos(a);
					v[2 * i + 1] = d * Math.sin(a);
				}
				default -> v[2 * i] = i == 0 ? 0 : 8 * s; // pill
			}
		}
		return Shape.path(v).rounded(kind == 0 ? 6 : kind == 1 ? 4.5 : kind == 2 ? 2.8 : 5);
	}

	/** Figure 15: the same problem from many random starts gives as many designs to choose from. */
	static void seeds() {
		Canvas c = new Canvas(1750, 1080, Canvas.CREAM);
		for (int i = 0; i < 18; i++) {
			Geometry region = Canvas.text("A", FONT, 300, 25 + 290 * (i % 6), 30 + 355 * (i / 6));
			Siggraph.elastica(c, region, new Random(100 + i));
		}
		c.save("seeds");
	}

	/**
	 * Figure 11: flattening a surface so that no part of it overlaps any other. The surface is a ramp
	 * that winds round for more than a full turn, so its natural flat shape would lie on top of itself.
	 * Every vertex starts at a random position.
	 */
	static void flatten() {
		Canvas c = new Canvas(1140, 400, Canvas.CREAM);
		int n = 34;
		double inner = 45, outer = 85, turn = 2.7 * Math.PI, side = 340;
		double[][] rest = new double[2 * (n + 1)][];
		for (int i = 0; i <= n; i++) {
			double a = turn * i / n;
			rest[2 * i] = new double[] { inner * Math.cos(a), inner * Math.sin(a), 5 * a };
			rest[2 * i + 1] = new double[] { outer * Math.cos(a), outer * Math.sin(a), 5 * a };
		}
		int[][] tris = new int[2 * n][];
		for (int i = 0; i < n; i++) {
			int a = 2 * i;
			tris[2 * i] = new int[] { a, a + 1, a + 2 };
			tris[2 * i + 1] = new int[] { a + 1, a + 3, a + 2 };
		}
		double area = 0.5 * turn * (outer * outer - inner * inner);

		Random r = new Random(1);
		Layout l = new Layout();
		RigidBody frame = l.add(Shape.rectangle(side, side), 950, 200);
		Param[][] p = new Param[rest.length][];
		for (int i = 0; i < p.length; i++) {
			p[i] = new Param[] { l.param(950 + side * (r.nextDouble() - 0.5)), l.param(200 + side * (r.nextDouble() - 0.5)) };
		}
		List<FlexibleBody> bodies = new ArrayList<>();
		Map<Body, int[]> corners = new HashMap<>();
		for (int[] t : tris) {
			FlexibleBody b = l.addFlexible(Shape.polygon(0, 0, 1, 0, 0, 1), p[t[0]][0], p[t[0]][1], p[t[1]][0], p[t[1]][1],
					p[t[2]][0], p[t[2]][1]);
			bodies.add(b);
			corners.put(b, t);
		}
		for (int i = 0; i < tris.length; i++) {
			ramp(c, rest, tris[i], i / (double) tris.length);
		}
		drawMesh(c, bodies, -375);

		l.minimize(Energies.scaled(0.02, Energies.dirichlet(p, tris, rest)));
		// total area, in units of length so that it is on a par with the other penalties
		l.require(t -> {
			Var sum = t.constant(0);
			for (FlexibleBody b : bodies) {
				sum = sum.add(Energies.area(t, b));
			}
			return sum.neg().add(area).div(100);
		});
		// each triangle the right way up
		for (FlexibleBody b : bodies) {
			l.require(t -> Energies.area(t, b).neg().add(0.2 * area / tris.length).div(10));
		}
		l.disjoint(bodies).padding(1).onlyIf((a, b) -> {
			for (int i : corners.get(a)) {
				for (int j : corners.get(b)) {
					if (i == j) {
						return false; // neighbours in the mesh may touch
					}
				}
			}
			return true;
		});
		l.contains(frame, bodies).padding(3);
		report("flatten", l.solve());
		c.stroke(frame.geometry(), INK, 1.5);
		drawMesh(c, bodies, 0);
		c.save("flatten");
	}

	private static void drawMesh(Canvas c, List<FlexibleBody> tris, double dx) {
		for (int i = 0; i < tris.size(); i++) {
			Geometry g = org.locationtech.jts.geom.util.AffineTransformation.translationInstance(dx, 0).transform(tris.get(i).geometry());
			c.fill(g, alpha(palette(i / (double) tris.size()), dx == 0 ? 255 : 90)).stroke(g, INK, 0.8);
		}
	}

	/** An oblique view of one triangle of the original surface. */
	private static void ramp(Canvas c, double[][] rest, int[] t, double shade) {
		double[] v = new double[6];
		for (int k = 0; k < 3; k++) {
			double[] q = rest[t[k]];
			v[2 * k] = 190 + 1.7 * q[0];
			v[2 * k + 1] = 270 + 0.6 * q[1] - 3 * q[2];
		}
		Geometry g = Shape.polygon(v).toGeometry();
		c.fill(g, palette(shade)).stroke(g, INK, 0.8);
	}
}
