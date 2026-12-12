/*-
 * #%L
 * Software for the reconstruction of multi-view microscopic acquisitions
 * like Selective Plane Illumination Microscopy (SPIM) Data.
 * %%
 * Copyright (C) 2012 - 2026 Multiview Reconstruction developers.
 * %%
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as
 * published by the Free Software Foundation, either version 2 of the
 * License, or (at your option) any later version.
 * 
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 * 
 * You should have received a copy of the GNU General Public
 * License along with this program.  If not, see
 * <http://www.gnu.org/licenses/gpl-2.0.html>.
 * #L%
 */
package net.preibisch.mvrecon.process.interestpointregistration.global.convergence;

import mpicbg.models.TileConfiguration;

public class SimpleIterativeConvergenceStrategy extends IterativeConvergenceStrategy
{
	/**
	 * Default value for {@link #minMaxError}, used by the constructors that do not
	 * name one. Upstream this field was the only value there was; keeping it as the
	 * default leaves every existing caller's behaviour unchanged.
	 */
	public static double defaultMinMaxError = 0.75; // three-quarters of a pixel, ok.

	final double relativeThreshold;
	final double absoluteThreshold;

	/**
	 * Absolute floor (px) on the bar a link must clear to be dropped.
	 *
	 * The two conditions in {@link #isConverged} are AND-ed, so the loop keeps
	 * removing links only while
	 *
	 * <pre>maxErr &gt; max( relativeThreshold * avgErr, minMaxError )</pre>
	 *
	 * which makes this an absolute floor on the removal bar: a configuration whose
	 * worst tile already sits below it has converged, however small its average is.
	 *
	 * That is the guard against runaway pruning. When the average is excellent
	 * (~1 px) and a real residual sits a few px above it, the RELATIVE bar is
	 * unreachable -- and because the link-removal step refuses to disconnect a tile
	 * with only one connection left, the residual that pins maxErr can be
	 * unremovable. The loop then removes good links instead, round after round,
	 * until the graph fragments. A floor above that residual stops the loop at the
	 * outset rather than letting it eat the graph.
	 */
	static double minMaxError;

	public SimpleIterativeConvergenceStrategy(
			final double maxAllowedError,
			final int maxIterations,
			final int maxPlateauwidth,
			final double relativeThreshold,
			final double absoluteThreshold )
	{
		this( maxAllowedError, maxIterations, maxPlateauwidth, relativeThreshold, absoluteThreshold, defaultMinMaxError );
	}

	public SimpleIterativeConvergenceStrategy(
			final double maxAllowedError,
			final int maxIterations,
			final int maxPlateauwidth,
			final double relativeThreshold,
			final double absoluteThreshold,
			final double minMaxError )
	{
		super( maxAllowedError, maxIterations, maxPlateauwidth );

		this.relativeThreshold = relativeThreshold;
		this.absoluteThreshold = absoluteThreshold;
		this.minMaxError = minMaxError;
	}

	public SimpleIterativeConvergenceStrategy(
			final double maxAllowedError,
			final double relativeThreshold,
			final double absoluteThreshold )
	{
		this( maxAllowedError, relativeThreshold, absoluteThreshold, defaultMinMaxError );
	}

	public SimpleIterativeConvergenceStrategy(
			final double maxAllowedError,
			final double relativeThreshold,
			final double absoluteThreshold,
			final double minMaxError )
	{
		super( maxAllowedError );

		this.relativeThreshold = relativeThreshold;
		this.absoluteThreshold = absoluteThreshold;
		this.minMaxError = minMaxError;
	}

	public double getMinMaxError() { return minMaxError; }

	@Override
	public boolean isConverged( TileConfiguration tc )
	{
		double avgErr = tc.getError();
		double maxErr = tc.getMaxError();

		// the minMaxError makes sure that no links are dropped if the maximal error is already below a pixel
		// (it defaults to three-quarters of a pixel; raise it to floor the removal bar -- see the field)
		if ( ( ( avgErr*relativeThreshold < maxErr && maxErr > minMaxError ) || avgErr > absoluteThreshold ) )
			return false;
		else
			return true;
	}
}
