package minkowskipenalties;

import java.util.Arrays;

/**
 * The boundary of the Minkowski difference C = P - Q, by reduced convolution (Behar and Lien 2011,
 * as used in paper §3.3).
 *
 * <p>The reduced convolution pairs each edge of one shape with those convex vertices of the other
 * whose normal cone contains the edge's normal. That gives a superset of the boundary of C. The
 * surplus consists of pieces lying inside C ("false loops" and the parts beyond a crossing). Rather
 * than build the whole arrangement and strip these out, {@link #nearest} visits segments in order
 * of distance from the query, splits each at its crossings when it is reached, and stops at the
 * first piece that a collision test shows to be on the true boundary. Splits and test results are
 * kept, so an instance gets faster as it is reused. That is the common case of shapes which only
 * translate, where C can be cached (paper §3.3, "Acceleration").
 */
final class MinkowskiDifference {

	private final Region p, q;
	private final double eps;
	/** Every convolution segment is on the boundary, so there is nothing to split or test. */
	private final boolean clean;

	private int n;
	private double[] ax = new double[32], ay = new double[32], bx = new double[32], by = new double[32];
	/** Outward unit normals. */
	private double[] nx = new double[32], ny = new double[32];
	/** Edge or vertex (start == end) of P and Q which generated the segment. */
	private int[] p0 = new int[32], p1 = new int[32], q0 = new int[32], q1 = new int[32];

	/** Per segment, once visited: ascending cut parameters from 0 to 1. */
	private double[][] cuts;
	/** The segment crossed at each cut, or -1. */
	private int[][] partner;
	/** Per piece between cuts: 0 untested, 1 on the boundary, 2 inside C. */
	private byte[][] state;
	private boolean knownEmpty;

	MinkowskiDifference(Region p, Region q) {
		this.p = p;
		this.q = q;
		double scale = Math.max(Math.max(p.maxX - p.minX, p.maxY - p.minY), Math.max(q.maxX - q.minX, q.maxY - q.minY));
		scale = Math.max(scale, 1e-6 * Math.max(Math.max(Math.abs(p.minX), Math.abs(p.maxX)), Math.max(Math.abs(p.minY), Math.abs(p.maxY))));
		eps = 1e-9 * scale;
		clean = (p.convex && q.convex) || p.isPoint() || q.isPoint();

		for (int i = 0; i < p.n; i++) {
			if (p.next[i] == i) {
				continue;
			}
			double ex = p.ux[i], ey = p.uy[i];
			for (int j = 0; j < q.n; j++) {
				if (q.convexCorner[j]) {
					int j0 = q.prev[j];
					if (inCone(-q.ux[j0], -q.uy[j0], -q.ux[j], -q.uy[j], ex, ey)) {
						add(i, p.next[i], j, j, ex, ey);
					}
				}
			}
		}
		for (int j = 0; j < q.n; j++) {
			if (q.next[j] == j) {
				continue;
			}
			double ex = -q.ux[j], ey = -q.uy[j];
			for (int i = 0; i < p.n; i++) {
				if (p.convexCorner[i]) {
					int i0 = p.prev[i];
					if (inCone(p.ux[i0], p.uy[i0], p.ux[i], p.uy[i], ex, ey)) {
						add(i, i, j, q.next[j], ex, ey);
					}
				}
			}
		}
		if (!clean) {
			cuts = new double[n][];
			partner = new int[n][];
			state = new byte[n][];
		}
	}

	/** Is direction e within the left turn from direction "in" to direction "out"? */
	private static boolean inCone(double inx, double iny, double outx, double outy, double ex, double ey) {
		final double tol = Region.ANGLE_TOL;
		return inx * ey - iny * ex >= -tol && ex * outy - ey * outx >= -tol
				&& ex * (inx + outx) + ey * (iny + outy) >= -tol;
	}

	private void add(int i0, int i1, int j0, int j1, double ex, double ey) {
		if (n == ax.length) {
			int c = 2 * n;
			ax = Arrays.copyOf(ax, c);
			ay = Arrays.copyOf(ay, c);
			bx = Arrays.copyOf(bx, c);
			by = Arrays.copyOf(by, c);
			nx = Arrays.copyOf(nx, c);
			ny = Arrays.copyOf(ny, c);
			p0 = Arrays.copyOf(p0, c);
			p1 = Arrays.copyOf(p1, c);
			q0 = Arrays.copyOf(q0, c);
			q1 = Arrays.copyOf(q1, c);
		}
		ax[n] = p.x[i0] - q.x[j0];
		ay[n] = p.y[i0] - q.y[j0];
		bx[n] = p.x[i1] - q.x[j1];
		by[n] = p.y[i1] - q.y[j1];
		nx[n] = ey;
		ny[n] = -ex;
		p0[n] = i0;
		p1[n] = i1;
		q0[n] = j0;
		q1[n] = j1;
		n++;
	}

	/** Parameter in [t0,t1] of the point of segment k nearest to (x,y). */
	private double project(int k, double x, double y, double t0, double t1) {
		double dx = bx[k] - ax[k], dy = by[k] - ay[k];
		double t = ((x - ax[k]) * dx + (y - ay[k]) * dy) / (dx * dx + dy * dy);
		return t <= t0 ? t0 : Math.min(t, t1);
	}

	private double dist2(int k, double t, double x, double y) {
		double dx = ax[k] + t * (bx[k] - ax[k]) - x, dy = ay[k] + t * (by[k] - ay[k]) - y;
		return dx * dx + dy * dy;
	}

	private void split(int k) {
		double dx = bx[k] - ax[k], dy = by[k] - ay[k], len = Math.sqrt(dx * dx + dy * dy);
		double lx = Math.min(ax[k], bx[k]) - eps, hx = Math.max(ax[k], bx[k]) + eps;
		double ly = Math.min(ay[k], by[k]) - eps, hy = Math.max(ay[k], by[k]) + eps;
		double tol = eps / len;
		double[] ts = new double[8];
		int[] who = new int[8];
		int m = 0;
		for (int s = 0; s < n; s++) {
			if (s == k || (ax[s] < lx && bx[s] < lx) || (ax[s] > hx && bx[s] > hx) || (ay[s] < ly && by[s] < ly)
					|| (ay[s] > hy && by[s] > hy)) {
				continue;
			}
			// signed distances of the ends of s from the line of k
			double sa = (ax[s] - ax[k]) * nx[k] + (ay[s] - ay[k]) * ny[k];
			double sb = (bx[s] - ax[k]) * nx[k] + (by[s] - ay[k]) * ny[k];
			if ((sa > eps && sb > eps) || (sa < -eps && sb < -eps)) {
				continue;
			}
			if (m + 2 > ts.length) {
				ts = Arrays.copyOf(ts, 2 * m);
				who = Arrays.copyOf(who, 2 * m);
			}
			if (Math.abs(sa - sb) <= 4 * eps) {
				// collinear overlap: status may change where the other segment starts or ends
				for (int e = 0; e < 2; e++) {
					double px = e == 0 ? ax[s] : bx[s], py = e == 0 ? ay[s] : by[s];
					double t = ((px - ax[k]) * dx + (py - ay[k]) * dy) / (len * len);
					if (t > tol && t < 1 - tol) {
						ts[m] = t;
						who[m++] = -1;
					}
				}
			} else {
				double u = sa / (sa - sb);
				u = Math.max(0, Math.min(1, u));
				double px = ax[s] + u * (bx[s] - ax[s]), py = ay[s] + u * (by[s] - ay[s]);
				double t = ((px - ax[k]) * dx + (py - ay[k]) * dy) / (len * len);
				if (t > tol && t < 1 - tol) {
					ts[m] = t;
					who[m++] = s;
				}
			}
		}
		// insertion sort: few cuts, and two arrays to keep in step
		for (int i = 1; i < m; i++) {
			double t = ts[i];
			int w = who[i], j = i - 1;
			for (; j >= 0 && ts[j] > t; j--) {
				ts[j + 1] = ts[j];
				who[j + 1] = who[j];
			}
			ts[j + 1] = t;
			who[j + 1] = w;
		}
		double[] c = new double[m + 2];
		int[] w = new int[m + 2];
		System.arraycopy(ts, 0, c, 1, m);
		System.arraycopy(who, 0, w, 1, m);
		c[m + 1] = 1;
		w[0] = -1;
		w[m + 1] = -1;
		cuts[k] = c;
		partner[k] = w;
		state[k] = new byte[m + 1];
	}

	/** Is piece i of segment k on the boundary of C? True iff P and Q separate just outside it. */
	private boolean onBoundary(int k, int i) {
		if (state[k][i] == 0) {
			double t = 0.5 * (cuts[k][i] + cuts[k][i + 1]);
			double x = ax[k] + t * (bx[k] - ax[k]) + eps * nx[k];
			double y = ay[k] + t * (by[k] - ay[k]) + eps * ny[k];
			state[k][i] = p.overlaps(q, x, y) ? (byte) 2 : 1;
		}
		return state[k][i] == 1;
	}

	/**
	 * Signed distance from (x,y), a point inside C, to the boundary of C, with derivatives. Returns
	 * null if C has no boundary. That happens when P is the complement of a container into which Q
	 * does not fit at all.
	 */
	synchronized Contact nearest(double x, double y) {
		if (knownEmpty) {
			return null;
		}
		if (clean) {
			int best = -1;
			double bt = 0, bd = Double.POSITIVE_INFINITY;
			for (int k = 0; k < n; k++) {
				double t = project(k, x, y, 0, 1), d = dist2(k, t, x, y);
				if (d < bd) {
					bd = d;
					bt = t;
					best = k;
				}
			}
			return best < 0 ? null : contact(best, bt, -1, x, y);
		}
		Heap heap = new Heap(n);
		for (int k = 0; k < n; k++) {
			heap.push(dist2(k, project(k, x, y, 0, 1), x, y), k, -1);
		}
		while (heap.size > 0) {
			int k = heap.seg[0], i = heap.piece[0];
			heap.pop();
			if (i < 0) {
				if (cuts[k] == null) {
					split(k);
				}
				double[] c = cuts[k];
				double minLen = 2 * eps / Math.hypot(bx[k] - ax[k], by[k] - ay[k]);
				for (int j = 0; j + 1 < c.length; j++) {
					if (state[k][j] != 2 && c[j + 1] - c[j] > minLen) {
						heap.push(dist2(k, project(k, x, y, c[j], c[j + 1]), x, y), k, j);
					}
				}
			} else if (onBoundary(k, i)) {
				double t0 = cuts[k][i], t1 = cuts[k][i + 1], t = project(k, x, y, t0, t1);
				return contact(k, t, t == t0 ? partner[k][i] : t == t1 ? partner[k][i + 1] : -1, x, y);
			}
		}
		knownEmpty = true;
		return null;
	}

	private Contact contact(int k, double t, int other, double x, double y) {
		double vx = ax[k] + t * (bx[k] - ax[k]) - x, vy = ay[k] + t * (by[k] - ay[k]) - y;
		double d = Math.sqrt(vx * vx + vy * vy);
		Contact c = new Contact(-d);
		if ((t > 0 && t < 1 && other < 0) || d <= eps) {
			emit(c, k, t, nx[k], ny[k]);
			return c;
		}
		double mx = vx / d, my = vy / d;
		if (other >= 0) {
			// A reflex vertex of C, where segments k and o cross. It moves so that it stays on both
			// lines, i.e. n_k.dc = n_k.dm_k and n_o.dc = n_o.dm_o, where m_k and m_o are the material
			// points on each segment. Writing the direction as a n_k + b n_o gives the derivative.
			double det = nx[k] * ny[other] - ny[k] * nx[other];
			if (Math.abs(det) > 1e-9) {
				double a = (mx * ny[other] - my * nx[other]) / det;
				double b = (nx[k] * my - ny[k] * mx) / det;
				if (a >= -1e-6 && b >= -1e-6 && a + b < 20) {
					double u = project(other, x + vx, y + vy, 0, 1);
					emit(c, k, t, a * nx[k], a * ny[k]);
					emit(c, other, u, b * nx[other], b * ny[other]);
					return c;
				}
			}
		}
		emit(c, k, t, mx, my);
		return c;
	}

	/** d(phi) = -n.(dp - dq), for outward normal n, whichever side of the boundary we are on. */
	private void emit(Contact c, int k, double t, double mx, double my) {
		c.add(p.src[p0[k]], p.src[p1[k]], p0[k] == p1[k] ? 0 : t, q.src[q0[k]], q.src[q1[k]], q0[k] == q1[k] ? 0 : t, -mx, -my);
	}

	/** Binary min-heap on doubles with a (segment, piece) payload. */
	private static final class Heap {
		double[] key;
		int[] seg, piece;
		int size;

		Heap(int n) {
			key = new double[n + 16];
			seg = new int[n + 16];
			piece = new int[n + 16];
		}

		void push(double k, int s, int p) {
			if (size == key.length) {
				key = Arrays.copyOf(key, 2 * size);
				seg = Arrays.copyOf(seg, 2 * size);
				piece = Arrays.copyOf(piece, 2 * size);
			}
			int i = size++;
			while (i > 0) {
				int j = (i - 1) >> 1;
				if (key[j] <= k) {
					break;
				}
				move(j, i);
				i = j;
			}
			key[i] = k;
			seg[i] = s;
			piece[i] = p;
		}

		void pop() {
			int last = --size;
			double k = key[last];
			int s = seg[last], p = piece[last], i = 0;
			while (2 * i + 1 < size) {
				int j = 2 * i + 1;
				if (j + 1 < size && key[j + 1] < key[j]) {
					j++;
				}
				if (key[j] >= k) {
					break;
				}
				move(j, i);
				i = j;
			}
			key[i] = k;
			seg[i] = s;
			piece[i] = p;
		}

		private void move(int from, int to) {
			key[to] = key[from];
			seg[to] = seg[from];
			piece[to] = piece[from];
		}
	}
}
