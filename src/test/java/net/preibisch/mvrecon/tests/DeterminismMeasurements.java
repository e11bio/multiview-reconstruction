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

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;
import java.util.Random;
import java.util.TreeSet;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;

import org.jdom2.output.Format;
import org.jdom2.output.XMLOutputter;
import org.junit.jupiter.api.Test;

import mpicbg.spim.data.sequence.ViewId;
import net.imglib2.FinalInterval;
import net.imglib2.FinalRealInterval;
import net.imglib2.RandomAccess;
import net.imglib2.img.array.ArrayImg;
import net.imglib2.img.array.ArrayImgs;
import net.imglib2.img.basictypeaccess.array.FloatArray;
import net.imglib2.realtransform.Translation3D;
import net.imglib2.type.numeric.real.FloatType;
import net.imglib2.util.ValuePair;
import net.imglib2.view.Views;
import net.preibisch.mvrecon.fiji.spimdata.interestpoints.InterestPoint;
import net.preibisch.mvrecon.fiji.spimdata.stitchingresults.PairwiseStitchingResult;
import net.preibisch.mvrecon.fiji.spimdata.stitchingresults.StitchingResults;
import net.preibisch.mvrecon.fiji.spimdata.stitchingresults.XmlIoStitchingResults;
import net.preibisch.mvrecon.process.interestpointdetection.methods.dog.DoGImgLib2;
import net.preibisch.mvrecon.process.interestpointregistration.pairwise.constellation.grouping.Group;

/**
 * Measurements, not tests (pp-i51n4.5): each prints what it found (lines starting MEASURE) and asserts nothing. The
 * class name is outside surefire's default patterns, so a build never runs it; run it by name with
 * {@code -Dtest=DeterminismMeasurements -Dsurefire.failIfNoSpecifiedTests=false}.
 *
 * 4. XmlIoStitchingResults writes the views of one group in the group's HashSet order. With groups of several views,
 *    does the XML change with the order the views were added in?
 * 5. Does the DoG's peak list depend on the thread count, or on the cell size (810481b restored {128, 128, 64} and
 *    says the cell size changes no value)?
 */
public class DeterminismMeasurements
{
	@Test
	void groupsOfSeveralViewsInTheStitchingXml()
	{
		int configurations = 0, runs = 0, differ = 0;
		for ( long seed = 1; seed <= 40; ++seed )
		{
			++configurations;
			String reference = null;
			for ( long order = 0; order < 6; ++order )
			{
				final String xml = groupedStitchingXml( seed, 20, order );
				if ( reference == null )
				{
					reference = xml;
					continue;
				}
				++runs;
				if ( !reference.equals( xml ) )
					++differ;
			}
		}
		System.out.printf( "MEASURE item 4, stitching XML with groups of 2 to 6 views (setups up to 4000), views and results added in "
				+ "shuffled orders: %d configurations, %d runs against the first; the XML differs in %d%n", configurations, runs, differ );
	}

	/** As DeterminismPropertyTest.stitchingXml, but each group holds 2 to 6 views, added in a shuffled order too. */
	static String groupedStitchingXml( final long seed, final int pairs, final long orderSeed )
	{
		final Random rnd = new Random( seed );
		final Random order = new Random( orderSeed + 1000 );
		final List< PairwiseStitchingResult< ViewId > > results = new ArrayList<>();
		for ( int i = 0; i < pairs; ++i )
		{
			final Group< ViewId > a = group( rnd, order, 2 * i );
			final Group< ViewId > b = group( rnd, order, 2 * i + 1 );
			final double[] min = { 100 * rnd.nextDouble(), 100 * rnd.nextDouble(), 10 * rnd.nextDouble() };
			final double[] max = { min[ 0 ] + 50 * rnd.nextDouble(), min[ 1 ] + 50 * rnd.nextDouble(), min[ 2 ] + 5 * rnd.nextDouble() };
			results.add( new PairwiseStitchingResult<>( new ValuePair<>( a, b ), new FinalRealInterval( min, max ),
					new Translation3D( rnd.nextGaussian(), rnd.nextGaussian(), rnd.nextGaussian() ), rnd.nextDouble(), rnd.nextDouble() ) );
		}
		if ( orderSeed != 0 )
			Collections.shuffle( results, order );
		final StitchingResults stitchingResults = new StitchingResults();
		for ( final PairwiseStitchingResult< ViewId > result : results )
			stitchingResults.setPairwiseResultForPair( result.pair(), result );
		return new XMLOutputter( Format.getCompactFormat() ).outputString( new XmlIoStitchingResults().toXml( stitchingResults ) );
	}

	/** Group number g: 2 to 6 distinct setups drawn from 0 to 3999 by rnd, added in the order {@code order} draws. */
	static Group< ViewId > group( final Random rnd, final Random order, final int g )
	{
		final int size = 2 + rnd.nextInt( 5 );
		final TreeSet< Integer > setups = new TreeSet<>();
		while ( setups.size() < size )
			setups.add( rnd.nextInt( 4000 ) );
		final List< ViewId > views = new ArrayList<>();
		for ( final int s : setups )
			views.add( new ViewId( g % 3, s ) );
		Collections.shuffle( views, order );
		final Group< ViewId > group = new Group<>();
		for ( final ViewId v : views )
			group.getViews().add( v );
		return group;
	}

	@Test
	void dogPeaksAcrossThreadCountsAndCellSizes() throws Exception
	{
		final long[] size = { 192, 192, 96 };
		for ( long seed = 1; seed <= 3; ++seed )
		{
			final ArrayImg< FloatType, FloatArray > img = blobs( seed, size, 400 );
			final int[] cells = { 128, 128, 64 };
			final List< double[] > reference = peaks( img, 1, cells );
			final StringBuilder threads = new StringBuilder();
			for ( final int t : new int[] { 2, 4, 8 } )
			{
				final List< double[] > other = peaks( img, t, cells );
				threads.append( String.format( " %d threads: %s;", t, compare( reference, other ) ) );
			}
			final StringBuilder sizes = new StringBuilder();
			for ( final int[] c : new int[][] { { 32, 32, 16 }, { 96, 96, 64 }, { 192, 192, 96 } } )
			{
				final List< double[] > other = peaks( img, 1, c );
				sizes.append( String.format( " cells %s: %s;", Arrays.toString( c ), compare( reference, other ) ) );
			}
			System.out.printf( "MEASURE item 5, DoG on a generated %s image of 400 blobs (seed %d), %d peaks with 1 thread and cells "
					+ "[128, 128, 64]; against them:%s%s%n", Arrays.toString( size ), seed, reference.size(), threads, sizes );
		}
	}

	/** Gaussian blobs (sigma 2, amplitude 0.5 to 1) at random places, plus noise of 0.01. */
	static ArrayImg< FloatType, FloatArray > blobs( final long seed, final long[] size, final int count )
	{
		final Random rnd = new Random( seed );
		final ArrayImg< FloatType, FloatArray > img = ArrayImgs.floats( size );
		final float[] data = img.update( null ).getCurrentStorageArray();
		for ( int i = 0; i < data.length; ++i )
			data[ i ] = ( float ) ( 0.01 * rnd.nextGaussian() );
		final RandomAccess< FloatType > ra = img.randomAccess();
		for ( int b = 0; b < count; ++b )
		{
			final double[] c = { rnd.nextDouble() * size[ 0 ], rnd.nextDouble() * size[ 1 ], rnd.nextDouble() * size[ 2 ] };
			final double amplitude = 0.5 + 0.5 * rnd.nextDouble();
			for ( long z = Math.max( 0, ( long ) c[ 2 ] - 6 ); z < Math.min( size[ 2 ], ( long ) c[ 2 ] + 7 ); ++z )
				for ( long y = Math.max( 0, ( long ) c[ 1 ] - 6 ); y < Math.min( size[ 1 ], ( long ) c[ 1 ] + 7 ); ++y )
					for ( long x = Math.max( 0, ( long ) c[ 0 ] - 6 ); x < Math.min( size[ 0 ], ( long ) c[ 0 ] + 7 ); ++x )
					{
						final double r2 = ( x - c[ 0 ] ) * ( x - c[ 0 ] ) + ( y - c[ 1 ] ) * ( y - c[ 1 ] ) + ( z - c[ 2 ] ) * ( z - c[ 2 ] );
						ra.setPosition( new long[] { x, y, z } );
						ra.get().set( ( float ) ( ra.get().get() + amplitude * Math.exp( -r2 / 8.0 ) ) );
					}
		}
		return img;
	}

	/** The DoG's peaks in the order it returns them, as production calls it (mirror-single, quadratic localization). */
	static List< double[] > peaks( final ArrayImg< FloatType, FloatArray > img, final int threads, final int[] cells )
	{
		final ExecutorService service = Executors.newFixedThreadPool( threads );
		try
		{
			final ArrayList< InterestPoint > ips = DoGImgLib2.computeDoG(
					Views.extendMirrorSingle( img ), null, new FinalInterval( img ), 1.8, 0.005, 1, false, true, 0, 1,
					cells, service, null, null, false, 0.0 );
			final List< double[] > out = new ArrayList<>();
			for ( final InterestPoint ip : ips )
				out.add( ip.getL().clone() );
			return out;
		}
		finally
		{
			service.shutdown();
		}
	}

	/** Equal in order, or equal as a set, or else how many peaks are only on one side. */
	static String compare( final List< double[] > a, final List< double[] > b )
	{
		boolean sameOrder = a.size() == b.size();
		for ( int i = 0; sameOrder && i < a.size(); ++i )
			sameOrder = Arrays.equals( a.get( i ), b.get( i ) );
		if ( sameOrder )
			return "identical, in the same order";
		final TreeSet< String > sa = new TreeSet<>(), sb = new TreeSet<>();
		for ( final double[] p : a )
			sa.add( Arrays.toString( p ) );
		for ( final double[] p : b )
			sb.add( Arrays.toString( p ) );
		if ( sa.equals( sb ) )
			return "the same peaks in a different order";
		final TreeSet< String > onlyA = new TreeSet<>( sa ), onlyB = new TreeSet<>( sb );
		onlyA.removeAll( sb );
		onlyB.removeAll( sa );
		return String.format( "%d peaks; %d only in the reference, %d only here", b.size(), onlyA.size(), onlyB.size() );
	}
}
