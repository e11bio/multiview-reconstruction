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
package net.preibisch.mvrecon.process.interestpointregistration.pairwise.methods.ransac;

import static org.junit.jupiter.api.Assertions.assertEquals;

import java.util.ArrayList;
import java.util.List;

import org.junit.jupiter.api.Test;

import mpicbg.models.NotEnoughDataPointsException;
import mpicbg.models.PointMatch;
import mpicbg.models.TranslationModel3D;
import net.preibisch.legacy.mpicbg.PointMatchGeneric;
import net.preibisch.mvrecon.fiji.spimdata.interestpoints.InterestPoint;

/**
 * RANSAC with the default parameters keeps the matches the RANSAC before 9.1 kept (e11bio, pp-i51n4.1).
 * <p>
 * Before 9.1, {@link RANSAC#computeRANSAC} called mpicbg's 5-argument {@code filterRansac}. Its final filter refits
 * the model and drops every match whose error is above 4 times the median, until none is dropped: {@code maxTrust} 4
 * ({@code AbstractModel.filterRansac}). 9.1 passes {@code maxTrust} from {@link RANSACParameters}, whose defaults are
 * meant to reproduce that call. A default of 3 drops the matches between 3 and 4 times the median that the call kept.
 * <p>
 * The fixture is 20 matches of one translation, each 0.5 px off it at right angles to x, in opposite pairs, and one
 * more 1.8 px off it along x. Every match is within RANSAC's error bound of the model any single match gives, so RANSAC
 * keeps all 21 whatever it samples. Fitted to all 21, the 20 are 0.507 px off and the last one 1.714 px, 3.38 times
 * the median: a {@code maxTrust} of 4 keeps it and one of 3 drops it.
 */
public class RANSACDefaultFilterTest
{
	/** The values BigStitcher-Spark's matching passes in our pipeline: -rme 3.0 -rmir 0.2, at least 12 matches. */
	private static final double MAX_EPSILON = 3.0;
	private static final double MIN_INLIER_RATIO = 0.2;
	private static final int MIN_NUM_MATCHES = 12;
	private static final int ITERATIONS = 1000;

	private static final String DROPPED =
			"the default RANSAC parameters dropped a match that mpicbg's 5-argument filterRansac keeps";

	private static ArrayList< PointMatchGeneric< InterestPoint > > candidates()
	{
		final double[] t = { 10, -5, 2 };
		final ArrayList< PointMatchGeneric< InterestPoint > > matches = new ArrayList<>();
		int id = 0;
		for ( int i = 0; i < 10; ++i )
		{
			final double angle = 2 * Math.PI * i / 10;
			for ( final int sign : new int[] { 1, -1 } )
			{
				final double[] a = { 7.0 * id, 3.0 * ( id % 5 ), 2.0 * ( id % 3 ) };
				matches.add( match( id++, a, t, new double[] { 0, sign * 0.5 * Math.cos( angle ), sign * 0.5 * Math.sin( angle ) } ) );
			}
		}
		matches.add( match( id, new double[] { 200, 50, 10 }, t, new double[] { 1.8, 0, 0 } ) );
		return matches;
	}

	private static PointMatchGeneric< InterestPoint > match( final int id, final double[] a, final double[] t, final double[] off )
	{
		final double[] b = new double[ 3 ];
		for ( int d = 0; d < 3; ++d )
			b[ d ] = a[ d ] + t[ d ] + off[ d ];
		return new PointMatchGeneric<>( new InterestPoint( id, a ), new InterestPoint( id, b ) );
	}

	/** How many matches RANSAC keeps of the fixture with these parameters, called as BigStitcher-Spark's matching calls it. */
	private static int keptBy( final RANSACParameters p )
	{
		final ArrayList< PointMatchGeneric< InterestPoint > > inliers = new ArrayList<>();
		RANSAC.computeRANSAC(
				candidates(), inliers, new ArrayList<>(), new TranslationModel3D(),
				p.getMaxEpsilon(), p.getMinInlierRatio(), p.getMinNumMatches(), p.getNumIterations(), p.multiConsensus(),
				p.getMaxTrust(), p.getFilterRansac() );
		return inliers.size();
	}

	/** How many matches mpicbg's 5-argument filterRansac, the call before 9.1, keeps of the fixture with these parameters. */
	private static int keptByFiveArgumentFilterRansac( final RANSACParameters p ) throws NotEnoughDataPointsException
	{
		final List< PointMatch > matches = new ArrayList<>( candidates() );
		final List< PointMatch > inliers = new ArrayList<>();
		new TranslationModel3D().filterRansac( matches, inliers, p.getNumIterations(), p.getMaxEpsilon(), p.getMinInlierRatio() );
		return inliers.size();
	}

	@Test
	public void theDefaultParametersKeepWhatTheFiveArgumentFilterRansacKeeps() throws NotEnoughDataPointsException
	{
		final RANSACParameters p = new RANSACParameters();
		assertEquals( 21, keptByFiveArgumentFilterRansac( p ), "mpicbg's 5-argument filterRansac keeps the whole fixture" );
		assertEquals( 21, keptBy( p ), DROPPED );
	}

	@Test
	public void theParametersBigStitcherSparkBuildsKeepWhatTheFiveArgumentFilterRansacKeeps() throws NotEnoughDataPointsException
	{
		// SparkGeometricDescriptorMatching builds its parameters with this constructor, which takes maxTrust and
		// filterRansac from the defaults.
		final RANSACParameters p = new RANSACParameters( MAX_EPSILON, MIN_INLIER_RATIO, MIN_NUM_MATCHES, ITERATIONS, false );
		assertEquals( 21, keptByFiveArgumentFilterRansac( p ), "mpicbg's 5-argument filterRansac keeps the whole fixture" );
		assertEquals( 21, keptBy( p ), DROPPED );
	}

	@Test
	public void aMaxTrustOfThreeDropsTheLastMatch()
	{
		// The fixture tells the two values apart, so the tests above are not passed by a fixture every maxTrust keeps.
		final RANSACParameters p = new RANSACParameters( MAX_EPSILON, MIN_INLIER_RATIO, MIN_NUM_MATCHES, ITERATIONS, false, 3.0, true );
		assertEquals( 20, keptBy( p ) );
	}
}
