package minkowskipenalties;

import java.util.Random;

/**
 * A handle on one number in a layout: either a degree of freedom the solver may change, or a
 * constant. Read it with {@link #get()}, or inside an objective with {@link Tape#get(Param)}.
 */
public final class Param {

	private final Layout layout;
	/** Index into the solver's variable vector, or -1 if constant. */
	final int index;
	/** Units per solver variable. Rotations are rescaled so that one step means about one pixel. */
	final double unit;
	private double constant;
	private boolean frozen;

	Param(Layout layout, int index, double unit, double constant) {
		this.layout = layout;
		this.index = index;
		this.unit = unit;
		this.constant = constant;
	}

	public boolean isFree() {
		return index >= 0;
	}

	/** Temporarily hides a free parameter from the solver, e.g. while the mouse is in charge of it. */
	public void freeze(boolean on) {
		if (frozen != on) {
			frozen = on;
			layout.touch();
		}
	}

	public double get() {
		return at(layout.x);
	}

	public void set(double v) {
		if (index >= 0) {
			layout.x[index] = v / unit;
		} else {
			constant = v;
		}
		layout.touch();
	}

	double at(double[] x) {
		return index >= 0 ? x[index] * unit : constant;
	}

	void addGradient(double g, double[] grad) {
		if (index >= 0 && !frozen) {
			grad[index] += g * unit;
		}
	}

	void jiggle(double[] x, double size, Random random) {
		shift(x, size * random.nextGaussian());
	}

	/** In solver units, which are all lengths. */
	void shift(double[] x, double by) {
		if (index >= 0 && !frozen) {
			x[index] += by;
		}
	}
}
