/*-
 * #%L
 * Software for the reconstruction of multi-view microscopic acquisitions
 * like Selective Plane Illumination Microscopy (SPIM) Data.
 * %%
 * Copyright (C) 2012 - 2025 Multiview Reconstruction developers.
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
package net.preibisch.mvrecon.tests;

import static org.junit.jupiter.api.Assertions.*;

import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.List;
import java.util.Random;

import org.jdom2.output.Format;
import org.jdom2.output.XMLOutputter;
import org.junit.jupiter.api.Test;

import mpicbg.models.Point;
import mpicbg.models.PointMatch;
import mpicbg.models.Tile;
import mpicbg.models.TileConfiguration;
import mpicbg.models.TranslationModel3D;
import mpicbg.spim.data.sequence.ViewId;
import net.imglib2.FinalRealInterval;
import net.imglib2.realtransform.Translation3D;
import net.imglib2.util.Pair;
import net.imglib2.util.ValuePair;
import net.preibisch.mvrecon.fiji.spimdata.stitchingresults.PairwiseStitchingResult;
import net.preibisch.mvrecon.fiji.spimdata.stitchingresults.StitchingResults;
import net.preibisch.mvrecon.fiji.spimdata.stitchingresults.XmlIoStitchingResults;
import net.preibisch.mvrecon.process.interestpointregistration.global.convergence.SimpleIterativeConvergenceStrategy;
import net.preibisch.mvrecon.process.interestpointregistration.global.linkremoval.MaxErrorLinkRemoval;
import net.preibisch.mvrecon.process.interestpointregistration.pairwise.constellation.grouping.Group;

/**
 * Determinism properties of the e11bio fork's fixes (pp-i51n4.5), on inputs generated from fixed seeds and built from
 * fresh objects on every repetition: tiles and point matches hash by identity, so a fresh construction draws the
 * orders of their hash sets anew, as a new run does.
 *
 * - a6f72097c: the link removal takes the same link whatever order the tiles were added in, including when two links
 *   tie for the worst (each link is also scored from both ends, an exact tie).
 * - 383d4adb4: the pairwise stitching results are written as the same XML whatever order they were added in.
 * - c66dff885: each convergence strategy keeps its own link-removal floor; making another does not change it.
 */
public class DeterminismPropertyTest
{
	@Test
	void theLinkRemovedIsTheSameWhateverTheTileOrder()
	{
		for ( long seed = 1; seed <= 20; ++seed )
		{
			String reference = null;
			for ( long order = 0; order < 6; ++order )
			{
				final String removed = removeOneLink( seed, 10, order );
				if ( reference == null )
					reference = removed;
				else
					assertEquals( reference, removed, "seed " + seed + ", tile order " + order + ": a different link was removed" );
			}
		}
	}

	@Test
	void theStitchingResultsXmlIsTheSameWhateverTheInsertionOrder()
	{
		for ( long seed = 1; seed <= 20; ++seed )
		{
			String reference = null;
			for ( long order = 0; order < 6; ++order )
			{
				final String xml = stitchingXml( seed, 30, order );
				if ( reference == null )
					reference = xml;
				else
					assertEquals( reference, xml, "seed " + seed + ", insertion order " + order + ": the stitching results XML differs" );
			}
		}
	}

	@Test
	void eachConvergenceStrategyKeepsItsOwnFloor()
	{
		// mean error 0.1 and worst link 1.0: with relative threshold 3, the worst link is "bad" unless the floor is above it
		final TileConfiguration tc = withErrors( 0.1, 1.0 );

		final SimpleIterativeConvergenceStrategy low = new SimpleIterativeConvergenceStrategy( 5, 3, 7, 0.5 );
		assertEquals( 0.5, low.getMinMaxError() );
		assertFalse( low.isConverged( tc ), "a floor of 0.5 under a worst link of 1.0 must keep removing links" );

		final SimpleIterativeConvergenceStrategy high = new SimpleIterativeConvergenceStrategy( 5, 3, 7, 2.0 );
		assertEquals( 2.0, high.getMinMaxError() );
		assertTrue( high.isConverged( tc ), "a floor of 2.0 over a worst link of 1.0 must stop removing links" );

		assertEquals( 0.5, low.getMinMaxError(), "making a second strategy changed the first one's floor" );
		assertFalse( low.isConverged( tc ), "making a second strategy changed the first one's decision" );

		final SimpleIterativeConvergenceStrategy byDefault = new SimpleIterativeConvergenceStrategy( 5, 3, 7 );
		assertEquals( SimpleIterativeConvergenceStrategy.defaultMinMaxError, byDefault.getMinMaxError() );
		assertEquals( 0.5, low.getMinMaxError(), "making a default strategy changed the first one's floor" );
	}

	/**
	 * A ring of {@code n} tiles keyed by ViewIds (0, k), each connected to its ring neighbours and the first half also
	 * to the tile opposite, with noisy displacements. Links (0, 1) and (2, 3) carry the same, largest displacements, so
	 * they tie for the worst. The tiles are added in the order {@code orderSeed} draws; one link is removed. Returns the
	 * removed pair and every remaining connection, in ViewId order.
	 */
	static String removeOneLink( final long seed, final int n, final long orderSeed )
	{
		final Random rnd = new Random( seed );
		final List< Tile< TranslationModel3D > > tiles = new ArrayList<>();
		final HashMap< ViewId, Tile< ? > > map = new HashMap<>();
		for ( int k = 0; k < n; ++k )
		{
			final Tile< TranslationModel3D > tile = new Tile<>( new TranslationModel3D() );
			tiles.add( tile );
			map.put( new ViewId( 0, k ), tile );
		}

		final double[][] tied = displacements( rnd, 8, 10 );
		for ( int k = 0; k < n; ++k )
		{
			final int ring = ( k + 1 ) % n;
			connect( rnd, tiles.get( k ), tiles.get( ring ), ( k == 0 || k == 2 ) ? tied : displacements( rnd, 8, 1 + 3 * rnd.nextDouble() ) );
			if ( k < n / 2 )
				connect( rnd, tiles.get( k ), tiles.get( k + n / 2 ), displacements( rnd, 8, 1 + 3 * rnd.nextDouble() ) );
		}

		final TileConfiguration tc = new TileConfiguration();
		final List< Integer > order = new ArrayList<>();
		for ( int k = 0; k < n; ++k )
			order.add( k );
		if ( orderSeed != 0 )
			Collections.shuffle( order, new Random( orderSeed ) );
		for ( final int k : order )
			tc.addTile( tiles.get( k ) );

		final Pair< Group< ViewId >, Group< ViewId > > removed = new MaxErrorLinkRemoval().removeLink( tc, map );

		final StringBuilder out = new StringBuilder( "removed " + views( removed.getA() ) + " - " + views( removed.getB() ) );
		for ( int k = 0; k < n; ++k )
		{
			final List< Integer > connected = new ArrayList<>();
			for ( final Tile< ? > other : tiles.get( k ).getConnectedTiles() )
				connected.add( tiles.indexOf( other ) );
			Collections.sort( connected );
			out.append( "; " ).append( k ).append( " -> " ).append( connected );
		}
		return out.toString();
	}

	/** {@code count} displacement vectors of length about {@code scale}, noisy, with non-dyadic coordinates. */
	static double[][] displacements( final Random rnd, final int count, final double scale )
	{
		final double[][] d = new double[ count ][ 3 ];
		for ( int i = 0; i < count; ++i )
			for ( int j = 0; j < 3; ++j )
				d[ i ][ j ] = scale * ( 0.4 + 0.2 * rnd.nextDouble() ) + 0.1 * rnd.nextGaussian();
		return d;
	}

	/** Matches whose second point is the first moved by each displacement; the points are drawn fresh. */
	static void connect( final Random rnd, final Tile< ? > a, final Tile< ? > b, final double[][] displacements )
	{
		final List< PointMatch > matches = new ArrayList<>();
		for ( final double[] d : displacements )
		{
			final double[] p = { 100 * rnd.nextDouble(), 100 * rnd.nextDouble(), 100 * rnd.nextDouble() };
			matches.add( new PointMatch( new Point( p.clone() ), new Point( new double[] { p[ 0 ] + d[ 0 ], p[ 1 ] + d[ 1 ], p[ 2 ] + d[ 2 ] } ) ) );
		}
		a.connect( b, matches );
	}

	/**
	 * {@code pairs} pairwise stitching results between single views, with random boxes, shifts and correlations, added
	 * in the order {@code orderSeed} draws, written by XmlIoStitchingResults: the XML as a string.
	 */
	static String stitchingXml( final long seed, final int pairs, final long orderSeed )
	{
		final Random rnd = new Random( seed );
		final List< PairwiseStitchingResult< ViewId > > results = new ArrayList<>();
		for ( int i = 0; i < pairs; ++i )
		{
			final Group< ViewId > a = new Group<>( new ViewId( 0, i ) );
			final Group< ViewId > b = new Group<>( new ViewId( 0, pairs + i ) );
			final double[] min = { 100 * rnd.nextDouble(), 100 * rnd.nextDouble(), 10 * rnd.nextDouble() };
			final double[] max = { min[ 0 ] + 50 * rnd.nextDouble(), min[ 1 ] + 50 * rnd.nextDouble(), min[ 2 ] + 5 * rnd.nextDouble() };
			results.add( new PairwiseStitchingResult<>( new ValuePair<>( a, b ), new FinalRealInterval( min, max ),
					new Translation3D( rnd.nextGaussian(), rnd.nextGaussian(), rnd.nextGaussian() ), rnd.nextDouble(), rnd.nextDouble() ) );
		}
		if ( orderSeed != 0 )
			Collections.shuffle( results, new Random( orderSeed ) );

		final StitchingResults stitchingResults = new StitchingResults();
		for ( final PairwiseStitchingResult< ViewId > result : results )
			stitchingResults.setPairwiseResultForPair( result.pair(), result );
		return new XMLOutputter( Format.getCompactFormat() ).outputString( new XmlIoStitchingResults().toXml( stitchingResults ) );
	}

	/** A configuration whose mean and worst errors are as given, as isConverged reads them. */
	static TileConfiguration withErrors( final double mean, final double worst )
	{
		return new TileConfiguration()
		{
			{
				error = mean;
				maxError = worst;
			}
		};
	}

	static List< ViewId > views( final Group< ViewId > group )
	{
		final List< ViewId > views = new ArrayList<>( group.getViews() );
		Collections.sort( views );
		return views;
	}
}
