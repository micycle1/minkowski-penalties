package minkowskipenalties.examples;

import static minkowskipenalties.examples.Canvas.INK;
import static minkowskipenalties.examples.Canvas.REGION;
import static minkowskipenalties.examples.Canvas.alpha;
import static minkowskipenalties.examples.Canvas.palette;

import minkowskipenalties.Body;
import minkowskipenalties.Energies;
import minkowskipenalties.FlexibleBody;
import minkowskipenalties.Layout;
import minkowskipenalties.RigidBody;
import minkowskipenalties.Shape;
import minkowskipenalties.Solver;
import minkowskipenalties.Var;

import org.locationtech.jts.geom.Envelope;
import org.locationtech.jts.geom.Geometry;

import java.awt.Font;
import java.util.ArrayList;
import java.util.List;
import java.util.Random;

/** The paper's Figure 1: each letter shows a different feature. */
public final class Siggraph {

	static final Font FONT = new Font("Inter", Font.BOLD, 1);
	private static final double H = 300, TOP = 50;

	public static void main(String[] args) {
		startClock();
		Canvas c = new Canvas(2140, 400, Canvas.CREAM);
		glyphs(c, letter("S", 40));
		nested(c, 290, 66);
		tangle(c, letter("G", 415), 0);
		tangle(c, letter("G", 720), 1);
		triangles(c, letter("R", 1000));
		elastica(c, letter("A", 1245), new Random(4));
		sticks(c, letter("P", 1545));
		graph(c, letter("H", 1810));
		c.save("siggraph");
	}

	static Geometry letter(String s, double x) {
		return Canvas.text(s, FONT, H, x, TOP);
	}

	/** (S) glyphs, with precise padding. */
	static void glyphs(Canvas c, Geometry region) {
		Random r = new Random(1);
		Layout l = new Layout();
		RigidBody s = l.add(region);
		List<RigidBody> glyphs = new ArrayList<>();
		for (int i = 0; i < 95; i++) {
			String ch = String.valueOf((char) ('A' + r.nextInt(26)));
			glyphs.add(l.add(Canvas.text(ch, FONT, 15 + 5 * r.nextDouble(), 0, 0)).movable().rotatable());
		}
		l.scatter(glyphs, region, r);
		glyphs.forEach(g -> g.rotated(0.6 * r.nextGaussian()));
		l.disjoint(glyphs).padding(2);
		l.contains(s, glyphs).padding(2);
		report("S", l.solve());
		c.fill(region, REGION);
		for (Body b : glyphs) {
			c.fill(b.geometry(), palette(r)).stroke(b.geometry(), INK, 0.8);
		}
	}

	/** (I) nested containment. The boxes' widths and heights are free, as well as their positions. */
	static void nested(Canvas c, double x, double w) {
		Random r = new Random(8);
		Layout l = new Layout();
		Geometry region = Shape.rectangle(w, H).toGeometry();
		region.apply((org.locationtech.jts.geom.CoordinateFilter) p -> {
			p.x += x + w / 2;
			p.y += TOP + H / 2;
		});
		RigidBody outer = l.add(region);
		List<FlexibleBody> panels = new ArrayList<>(), boxes = new ArrayList<>();
		List<RigidBody> dots = new ArrayList<>();
		for (int i = 0; i < 5; i++) {
			double cy = TOP + H * (i + 0.5) / 5;
			FlexibleBody panel = box(l, x + w * (0.25 + 0.5 * r.nextDouble()), cy, 40, 30);
			panels.add(panel);
			List<FlexibleBody> inner = new ArrayList<>();
			for (int j = 0; j < 2 + r.nextInt(2); j++) {
				FlexibleBody b = box(l, x + w * r.nextDouble(), cy + 25 * (r.nextDouble() - 0.5), 12, 12);
				inner.add(b);
				RigidBody dot = l.add(Shape.circle(2 + 4 * r.nextDouble()), b.param(0).get(), b.param(1).get()).movable();
				l.contains(b, dot).padding(2);
				dots.add(dot);
			}
			boxes.addAll(inner);
			l.disjoint(inner).padding(3);
			l.contains(panel, inner).padding(3);
		}
		l.disjoint(panels).padding(4);
		l.contains(outer, panels).padding(4);
		for (List<FlexibleBody> group : List.of(panels, boxes)) {
			for (FlexibleBody b : group) {
				// grow, but do not become too thin
				l.minimize(t -> {
					Var bw = t.get(b.param(2)).max(1), bh = t.get(b.param(3)).max(1);
					return bw.mul(bh).sqrt().neg().add(bw.div(bh).log().square().mul(8));
				});
				l.require(t -> t.get(b.param(2)).neg().add(4));
				l.require(t -> t.get(b.param(3)).neg().add(4));
			}
		}
		// start stiff: the order from top to bottom is worth keeping, so no passing through each other
		report("I", l.solver(Solver.Settings.DEFAULT.withInitialStiffness(1)).run());
		c.fill(region, INK);
		panels.forEach(b -> c.fill(b.geometry(), palette(r)));
		boxes.forEach(b -> c.fill(b.geometry(), palette(r)).stroke(b.geometry(), INK, 1));
		dots.forEach(b -> c.fill(b.geometry(), Canvas.CREAM).stroke(b.geometry(), INK, 1));
	}

	/** An axis-aligned rectangle parameterised by centre, width and height. */
	static FlexibleBody box(Layout l, double cx, double cy, double w, double h) {
		return l.addParametric(Shape.rectangle(1, 1), new double[] { cx, cy, w, h }, (t, p) -> {
			Var a = p[2].mul(0.5), b = p[3].mul(0.5);
			Var x0 = p[0].sub(a), x1 = p[0].add(a), y0 = p[1].sub(b), y1 = p[1].add(b);
			return new Var[] { x0, y0, x1, y0, x1, y1, x0, y1 };
		});
	}

	/** (GG) a wildly infeasible start, with everything four times too big, and what comes of it. */
	static void tangle(Canvas c, Geometry region, int phase) {
		Random r = new Random(3);
		Layout l = new Layout();
		RigidBody g = l.add(region);
		List<RigidBody> bodies = new ArrayList<>();
		for (int i = 0; i < 75; i++) {
			Shape s = Shape.regularPolygon(3 + r.nextInt(4), 9 + 5 * r.nextDouble());
			RigidBody b = l.add(s, 0, 0).movable().rotatable().scalable().scaled(2 + 4 * r.nextDouble());
			bodies.add(b);
			l.minimize(t -> t.get(b.logScale()).square().mul(50)); // would like to be its natural size
		}
		l.scatter(bodies, region.getEnvelope(), r);
		if (phase == 1) {
			l.disjoint(bodies).padding(1.5);
			l.contains(g, bodies).padding(1.5);
			report("G", l.solve());
		}
		c.fill(region, REGION);
		for (Body b : bodies) {
			c.fill(b.geometry(), alpha(palette(r), phase == 0 ? 70 : 255)).stroke(b.geometry(), INK, 1);
		}
	}

	/** (R) every vertex is free; triangles want to be large and equilateral (also Figure 2). */
	static void triangles(Canvas c, Geometry region) {
		Random r = new Random(5);
		Layout l = new Layout();
		RigidBody container = l.add(region);
		Envelope e = region.getEnvelopeInternal();
		List<FlexibleBody> tris = new ArrayList<>();
		for (int i = 0; i < 80; i++) {
			double x = e.getMinX() + e.getWidth() * r.nextDouble(), y = e.getMinY() + e.getHeight() * r.nextDouble();
			double[] v = new double[6];
			for (int k = 0; k < 3; k++) {
				double a = 2 * Math.PI * (k + 0.8 * r.nextDouble()) / 3;
				v[2 * k] = x + 25 * Math.cos(a);
				v[2 * k + 1] = y + 25 * Math.sin(a);
			}
			FlexibleBody t = l.addFlexible(Shape.polygon(v));
			tris.add(t);
			l.minimize(Energies.grow(t));
			l.minimize(Energies.scaled(0.004, Energies.equilateral(t)));
		}
		l.disjoint(tris).padding(1.5);
		l.contains(container, tris).padding(1.5);
		report("R", l.solve());
		c.fill(region, REGION);
		for (Body b : tris) {
			c.fill(b.geometry(), palette(r)).stroke(b.geometry(), INK, 0.8);
		}
	}

	/** (A) elastic curves weave between disks (also Figures 8 and 15). */
	static void elastica(Canvas c, Geometry region, Random r) {
		Layout l = new Layout();
		RigidBody container = l.add(region);
		List<RigidBody> disks = new ArrayList<>();
		for (int i = 0; i < 24; i++) {
			disks.add(l.add(Shape.circle(5 + 13 * Math.pow(r.nextDouble(), 2)), 0, 0).movable());
		}
		l.scatter(disks, region, r);
		Envelope e = region.getEnvelopeInternal();
		List<FlexibleBody> curves = new ArrayList<>();
		List<Body> pieces = new ArrayList<>();
		for (int k = 0; k < 2; k++) {
			int n = 60;
			double[] v = new double[2 * n];
			double cx = e.centre().x, cy = e.centre().y + 30, a = 2 * Math.PI * r.nextDouble();
			for (int i = 0; i < n; i++) {
				double t = a + 5 * i / (double) n;
				v[2 * i] = cx + (90 + 25 * k) * Math.cos(t) + 2 * r.nextGaussian();
				v[2 * i + 1] = cy + (90 + 25 * k) * Math.sin(t) + 2 * r.nextGaussian();
			}
			FlexibleBody curve = l.addFlexible(Shape.path(v).rounded(1));
			curves.add(curve);
			pieces.addAll(curve.edges());
			l.minimize(Energies.scaled(100, Energies.bending(curve)));
			l.minimize(Energies.scaled(1e-3, Energies.length(curve, 520)));
			l.minimize(Energies.scaled(0.05, Energies.evenSpacing(curve)));
		}
		l.disjoint(disks).padding(1);
		l.disjoint(pieces, disks).padding(1);
		l.contains(container, disks).padding(1);
		l.contains(container, pieces).padding(1);
		report("A", l.solve());
		c.fill(region, REGION);
		disks.forEach(b -> c.fill(b.geometry(), palette(r)).stroke(b.geometry(), INK, 1));
		curves.forEach(b -> c.spline(centreline(b), INK, 2));
	}

	static Geometry centreline(FlexibleBody b) {
		var p = new org.locationtech.jts.geom.Coordinate[b.vertexCount()];
		for (int i = 0; i < p.length; i++) {
			p[i] = new org.locationtech.jts.geom.Coordinate(b.x(i).get(), b.y(i).get());
		}
		return Canvas.GF.createLineString(p);
	}

	/** (P) open curves, which have no inside. */
	static void sticks(Canvas c, Geometry region) {
		Random r = new Random(2);
		Layout l = new Layout();
		RigidBody container = l.add(region);
		List<RigidBody> sticks = new ArrayList<>();
		for (int i = 0; i < 110; i++) {
			Shape s;
			if (r.nextInt(3) == 0) {
				double[] v = new double[16];
				double rad = 6 + 5 * r.nextDouble();
				for (int k = 0; k < 8; k++) {
					v[2 * k] = rad * Math.cos(Math.PI * k / 7);
					v[2 * k + 1] = rad * Math.sin(Math.PI * k / 7) - rad / 2;
				}
				s = Shape.path(v);
			} else {
				s = Shape.segment(20 + 22 * r.nextDouble());
			}
			sticks.add(l.add(s.rounded(1.25), 0, 0).movable().rotatable());
		}
		l.scatter(sticks, region, r);
		l.disjoint(sticks).padding(2);
		l.contains(container, sticks).padding(1);
		report("P", l.solve());
		c.fill(region, REGION);
		for (Body b : sticks) {
			c.fill(b.geometry(), palette(r)).stroke(b.geometry(), INK, 0.4);
		}
	}

	/** (H) graph layout with nodes of real size, kept apart and inside the letter. */
	static void graph(Canvas c, Geometry region) {
		Random r = new Random(6);
		Layout l = new Layout();
		RigidBody container = l.add(region);
		Envelope e = region.getEnvelopeInternal();
		int w = 9, h = 15;
		List<RigidBody> nodes = new ArrayList<>();
		List<int[]> edges = new ArrayList<>();
		for (int i = 0; i < w * h; i++) {
			nodes.add(l.add(Shape.circle(3 + 5 * r.nextDouble()), e.getMinX() + e.getWidth() * r.nextDouble(),
					e.getMinY() + e.getHeight() * r.nextDouble()).movable());
			if (i % w > 0) {
				edges.add(new int[] { i - 1, i });
			}
			if (i >= w) {
				edges.add(new int[] { i - w, i });
			}
		}
		int[][] ed = edges.toArray(new int[0][]);
		l.minimize(Energies.scaled(2e-3, Energies.spectral(nodes, ed)));
		l.require(Energies.spread(nodes, e.centre().x, e.centre().y, 112));
		l.disjoint(nodes).padding(2);
		l.contains(container, nodes).padding(2);
		report("H", l.solve());
		c.fill(region, REGION);
		for (int[] ij : ed) {
			RigidBody a = nodes.get(ij[0]), b = nodes.get(ij[1]);
			c.stroke(Shape.path(a.x().get(), a.y().get(), b.x().get(), b.y().get()).toGeometry(), alpha(INK, 160), 0.8);
		}
		for (int i = 0; i < nodes.size(); i++) {
			c.fill(nodes.get(i).geometry(), palette(i / (double) nodes.size())).stroke(nodes.get(i).geometry(), INK, 0.8);
		}
	}

	private static long last = System.nanoTime();

	static void startClock() {
		last = System.nanoTime();
	}

	/** Prints the outcome, and the time since the last report. */
	static void report(String name, Solver.Result r) {
		long now = System.nanoTime();
		System.out.printf("%-14s %-10s max violation %.4f  %5d iterations  %.2f s%n", name, r.feasible() ? "feasible" : "INFEASIBLE",
				r.maxViolation(), r.iterations(), (now - last) / 1e9);
		last = now;
	}
}
