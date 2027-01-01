package minkowskipenalties;

/**
 * Evaluates phi_C(0), the signed distance from the origin to C = P - (Q + d), and its derivative.
 *
 * <p>When the shapes are apart this is just the distance between them, found directly. Only when
 * they overlap is the Minkowski difference itself needed.
 */
final class PenetrationDepth {

	private PenetrationDepth() {
	}

	/** Supplies a (possibly cached) Minkowski difference of two regions. */
	interface Differences {
		MinkowskiDifference get(Region p, Region q);
	}

	/**
	 * @param cutoff a separation beyond which the caller does not care
	 * @return null if the shapes are apart by more than the cutoff
	 */
	static Contact evaluate(Region p, Region q, double dx, double dy, double cutoff, Differences cache) {
		if (!p.complement && gap(p, q, dx, dy) > cutoff) {
			return null;
		}
		if (!p.overlaps(q, dx, dy)) {
			return cutoff < 0 ? null : distance(p, q, dx, dy, cutoff);
		}
		boolean cannotFit = p.complement
				&& (q.maxX - q.minX > p.maxX - p.minX || q.maxY - q.minY > p.maxY - p.minY);
		Contact c = cannotFit ? null : cache.get(p, q).nearest(dx, dy);
		if (c != null) {
			return c;
		}
		return p.complement ? protrusion(p, q, dx, dy) : boundingBoxDepth(p, q, dx, dy);
	}

	/** Lower bound on the distance between two bounded regions. */
	private static double gap(Region p, Region q, double dx, double dy) {
		double gx = Math.max(0, Math.max(q.minX + dx - p.maxX, p.minX - q.maxX - dx));
		double gy = Math.max(0, Math.max(q.minY + dy - p.maxY, p.minY - q.maxY - dy));
		return Math.sqrt(gx * gx + gy * gy);
	}

	/** Distance between two regions which do not overlap. One of the closest points is a vertex. */
	private static Contact distance(Region p, Region q, double dx, double dy, double cutoff) {
		Nearest best = new Nearest();
		best.d2 = cutoff * cutoff;
		for (int j = 0; j < q.n; j++) {
			if (!q.twinVertex[j]) {
				best.vertexToEdges(q, j, dx, dy, p, 0, 0, false);
			}
		}
		for (int i = 0; i < p.n; i++) {
			if (!p.twinVertex[i]) {
				best.vertexToEdges(p, i, 0, 0, q, dx, dy, true);
			}
		}
		return best.vertex < 0 ? null : best.contact(p, q, dx, dy, 1);
	}

	/**
	 * Used when Q cannot be translated into the container at all (the paper leaves this case open; phi
	 * is then minus infinity). Returns minus the greatest depth to which any part of Q sticks out,
	 * which is still zero exactly when Q is contained, and still has a useful gradient: it draws the
	 * worst offender inwards, which turns, shrinks or bends Q if its parameters allow.
	 */
	private static Contact protrusion(Region p, Region q, double dx, double dy) {
		Contact worst = null;
		double[] ts = new double[8];
		for (int j = 0; j < q.n; j++) {
			if (q.twinVertex[j] && q.twinEdge[j]) {
				continue;
			}
			double ax = q.x[j] + dx, ay = q.y[j] + dy;
			if (!q.twinVertex[j] && p.contains(ax, ay)) {
				worst = deeper(worst, outside(p, q, j, j, 0, ax, ay));
			}
			int j2 = q.next[j];
			if (j2 == j || q.twinEdge[j]) {
				continue;
			}
			// an edge may leave and re-enter between two vertices that are both inside
			double ex = q.x[j2] + dx - ax, ey = q.y[j2] + dy - ay;
			int m = 0;
			for (int i = 0; i < p.n; i++) {
				double fx = p.x[p.next[i]] - p.x[i], fy = p.y[p.next[i]] - p.y[i];
				double det = ex * fy - ey * fx;
				if (det == 0) {
					continue;
				}
				double wx = p.x[i] - ax, wy = p.y[i] - ay;
				double t = (wx * fy - wy * fx) / det, u = (wx * ey - wy * ex) / det;
				if (t > 0 && t < 1 && u >= 0 && u <= 1) {
					if (m == ts.length) {
						ts = java.util.Arrays.copyOf(ts, 2 * m);
					}
					ts[m++] = t;
				}
			}
			java.util.Arrays.sort(ts, 0, m);
			for (int k = 0; k + 1 < m; k++) {
				double t = 0.5 * (ts[k] + ts[k + 1]);
				if (p.contains(ax + t * ex, ay + t * ey)) {
					worst = deeper(worst, bulge(p, q, j, j2, ax, ay, ex, ey, ts[k], ts[k + 1]));
				}
			}
		}
		// a hole or notch of the container may poke into the middle of Q
		for (int i = 0; i < p.n; i++) {
			if (q.contains(p.x[i] - dx, p.y[i] - dy)) {
				Nearest near = new Nearest();
				near.vertexToEdges(p, i, 0, 0, q, dx, dy, true);
				worst = deeper(worst, near.contact(p, q, dx, dy, -1));
			}
		}
		if (worst == null) {
			worst = new Contact(0);
		}
		worst.protrusion = true;
		return worst;
	}

	/**
	 * The point between parameters lo and hi of an edge which is farthest outside the container. It is
	 * where the distance stops growing, usually because it is equally far from two parts of the
	 * container's boundary. The derivative is then the blend of the two that leaves no slope along the
	 * edge.
	 */
	private static Contact bulge(Region p, Region q, int j0, int j1, double ax, double ay, double ex, double ey, double lo,
			double hi) {
		final double r = 0.6180339887498949;
		double a = lo, b = hi, u = b - r * (b - a), v = a + r * (b - a);
		double du = clearance(p, ax + u * ex, ay + u * ey), dv = clearance(p, ax + v * ex, ay + v * ey);
		for (int i = 0; i < 45; i++) {
			if (du < dv) {
				a = u;
				u = v;
				du = dv;
				v = a + r * (b - a);
				dv = clearance(p, ax + v * ex, ay + v * ey);
			} else {
				b = v;
				v = u;
				dv = du;
				u = b - r * (b - a);
				du = clearance(p, ax + u * ex, ay + u * ey);
			}
		}
		double t = 0.5 * (a + b), h = 1e-6 * (hi - lo);
		Contact left = outside(p, q, j0, j1, t - h, ax + (t - h) * ex, ay + (t - h) * ey);
		Contact right = outside(p, q, j0, j1, t + h, ax + (t + h) * ex, ay + (t + h) * ey);
		double sl = left.gx[0] * ex + left.gy[0] * ey, sr = right.gx[0] * ex + right.gy[0] * ey;
		double peak = -Math.min(left.phi, right.phi);
		if (sl > 0 && sr < 0) {
			// the search only brackets the peak; the two slopes locate it exactly
			peak = -left.phi + sl * (left.phi - right.phi - 2 * h * sr) / (sl - sr);
		}
		Contact c = new Contact(-peak);
		double w = Math.abs(sl - sr) < 1e-9 ? 0.5 : Math.max(0, Math.min(1, sr / (sr - sl)));
		for (int k = 0; k < 2; k++) {
			Contact f = k == 0 ? left : right;
			double s = k == 0 ? w : 1 - w;
			if (f.count > 0) {
				c.add(f.p0[0], f.p1[0], f.pt[0], f.q0[0], f.q1[0], f.qt[0], s * f.gx[0], s * f.gy[0]);
			}
		}
		return c;
	}

	private static double clearance(Region p, double x, double y) {
		Nearest near = new Nearest();
		near.pointToEdges(x, y, 0, p, 0, 0, false);
		return near.d2;
	}

	private static Contact outside(Region p, Region q, int j0, int j1, double t, double x, double y) {
		Nearest near = new Nearest();
		near.pointToEdges(x, y, j0, p, 0, 0, false);
		double d = Math.sqrt(near.d2);
		Contact c = new Contact(-d);
		if (d > 0) {
			c.add(p.src[near.edge], p.src[p.next[near.edge]], near.t, q.src[j0], q.src[j1], t, -(near.px - x) / d,
					-(near.py - y) / d);
		}
		return c;
	}

	private static Contact deeper(Contact a, Contact b) {
		return a == null || b.phi < a.phi ? b : a;
	}

	/**
	 * Depth along the coordinate axes only. A safety net for the case where rounding error leaves
	 * no usable boundary (e.g. nearly zero-area input); it always gives a way out.
	 */
	private static Contact boundingBoxDepth(Region p, Region q, double dx, double dy) {
		double[] depth = { p.maxX - q.minX - dx, q.maxX + dx - p.minX, p.maxY - q.minY - dy, q.maxY + dy - p.minY };
		int k = 0;
		for (int i = 1; i < 4; i++) {
			if (depth[i] < depth[k]) {
				k = i;
			}
		}
		double mx = k == 0 ? 1 : k == 1 ? -1 : 0, my = k == 2 ? 1 : k == 3 ? -1 : 0;
		int i0 = 0, j0 = 0;
		for (int i = 1; i < p.n; i++) {
			if (p.x[i] * mx + p.y[i] * my > p.x[i0] * mx + p.y[i0] * my) {
				i0 = i;
			}
		}
		for (int j = 1; j < q.n; j++) {
			if (q.x[j] * mx + q.y[j] * my < q.x[j0] * mx + q.y[j0] * my) {
				j0 = j;
			}
		}
		Contact c = new Contact(-Math.max(0, depth[k]));
		c.add(p.src[i0], p.src[i0], 0, q.src[j0], q.src[j0], 0, -mx, -my);
		return c;
	}

	/** Running nearest vertex/edge pair. */
	private static final class Nearest {
		double d2 = Double.POSITIVE_INFINITY;
		int vertex = -1, edge;
		boolean vertexOnP;
		double t, vx, vy, px, py;

		void vertexToEdges(Region v, int i, double vdx, double vdy, Region e, double edx, double edy, boolean onP) {
			pointToEdges(v.x[i] + vdx, v.y[i] + vdy, i, e, edx, edy, onP);
		}

		void pointToEdges(double x, double y, int i, Region e, double edx, double edy, boolean onP) {
			double lx = x - edx, ly = y - edy;
			double bx = Math.max(0, Math.max(e.minX - lx, lx - e.maxX)), by = Math.max(0, Math.max(e.minY - ly, ly - e.maxY));
			if (bx * bx + by * by > d2) {
				return;
			}
			for (int k = 0; k < e.n; k++) {
				if (e.twinEdge[k]) {
					continue;
				}
				double ax = e.x[k], ay = e.y[k];
				double ex = e.x[e.next[k]] - ax, ey = e.y[e.next[k]] - ay, len2 = ex * ex + ey * ey;
				double s = len2 == 0 ? 0 : ((lx - ax) * ex + (ly - ay) * ey) / len2;
				s = s <= 0 ? 0 : Math.min(s, 1);
				double cx = ax + s * ex - lx, cy = ay + s * ey - ly, d = cx * cx + cy * cy;
				if (d < d2) {
					d2 = d;
					vertex = i;
					edge = k;
					vertexOnP = onP;
					t = s;
					vx = x;
					vy = y;
					px = ax + s * ex + edx;
					py = ay + s * ey + edy;
				}
			}
		}

		Contact contact(Region p, Region q, double dx, double dy, int sign) {
			double d = Math.sqrt(d2);
			double gx, gy;
			Region e = vertexOnP ? q : p;
			if (d > 1e-12 * (1 + Math.abs(vx) + Math.abs(vy))) {
				// gradient with respect to P's point is along p - q
				gx = (vertexOnP ? vx - px : px - vx) / d * sign;
				gy = (vertexOnP ? vy - py : py - vy) / d * sign;
			} else {
				// touching: the direction is lost to rounding, but the edge's normal is not
				gx = vertexOnP ? e.uy[edge] : -e.uy[edge];
				gy = vertexOnP ? -e.ux[edge] : e.ux[edge];
				if (gx == 0 && gy == 0) {
					gx = 1; // coincident points, e.g. concentric circles: any way out will do
				}
			}
			Contact c = new Contact(sign * d);
			int v = (vertexOnP ? p : q).src[vertex], e0 = e.src[edge], e1 = e.src[e.next[edge]];
			if (vertexOnP) {
				c.add(v, v, 0, e0, e1, t, gx, gy);
			} else {
				c.add(e0, e1, t, v, v, 0, gx, gy);
			}
			return c;
		}
	}
}
