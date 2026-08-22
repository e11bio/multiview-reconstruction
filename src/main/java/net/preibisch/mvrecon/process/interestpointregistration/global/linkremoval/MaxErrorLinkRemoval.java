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
package net.preibisch.mvrecon.process.interestpointregistration.global.linkremoval;

import java.util.ArrayList;
import java.util.Collections;
import java.util.Date;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map.Entry;

import net.imglib2.util.Pair;
import net.imglib2.util.RealSum;
import net.imglib2.util.ValuePair;
import net.preibisch.legacy.io.IOFunctions;
import net.preibisch.mvrecon.process.interestpointregistration.global.pointmatchcreating.QualityPointMatch;
import net.preibisch.mvrecon.process.interestpointregistration.pairwise.constellation.grouping.Group;

import mpicbg.models.PointMatch;
import mpicbg.models.Tile;
import mpicbg.models.TileConfiguration;
import mpicbg.spim.data.sequence.ViewId;

public class MaxErrorLinkRemoval implements LinkRemovalStrategy
{
	private class ErrorMetric
	{
		final RealSum sum = new RealSum();
		final RealSum weights = new RealSum();
	}

	@Override
	public Pair< Group< ViewId >, Group< ViewId > > removeLink( final TileConfiguration tc, final HashMap< ViewId, ? extends Tile< ? > > map )
	{
		// tc.getTiles() is a HashSet, so its order follows identity hash codes and differs
		// from run to run. Both loops below keep the first of several equally bad candidates,
		// so that order decides which link is amputated whenever two of them tie - and one
		// different removal sends the rest of the solve down another path.
		final List< Tile< ? > > tiles = orderedTiles( tc, map );

		double maxError = 0.0;
		Tile< ? > t1 = null;

		for ( final Tile< ? > t : tiles )
		{
			t.updateCost();
			final double d = t.getDistance();
			if ( d > maxError ) {
				maxError = d;
				t1 = t;
			}
		}

		IOFunctions.println( "max error = " + maxError + " in group " + MaxErrorLinkRemoval.findGroup( t1, map ) );

		double worstInvScore = -Double.MAX_VALUE;
		Tile<?> worstTile1 = null;
		Tile<?> worstTile2 = null;

		for ( final Tile<?> t : tiles )
		{
			//System.out.println( "Inspecting group: " + findGroup( t, map ) );

			final int connected = t.getConnectedTiles().size();

			// we mustn't disconnect a tile entirely
			if ( connected <= 1 )
				continue;

			// insertion-ordered: the entries are read back below and the first best wins
			final LinkedHashMap< Tile< ? >, ErrorMetric > metrics = new LinkedHashMap<>();

			for ( final PointMatch pm : t.getMatches() )
			{
				final Tile<?> connectedTile = t.findConnectedTile( pm );

				// TODO: I think connectedTile can be null if it was linking to a tile that was removed in a previous round
				// since we only drop connections, but not pointmatches
				if ( connectedTile == null )
					continue;

				// make sure that pm is not the only connection of the connected tile either 
				if ( connectedTile.getConnectedTiles().size() <= 1 ) // NPE
					continue;

				double quality = 0.01; // between [0.01, 1.00]

				if ( QualityPointMatch.class.isInstance( pm ) )
					quality = ( (QualityPointMatch)pm ).getQuality(); // most likely cross correlation

				quality = Math.min( 1.0, quality );
				quality = Math.max( 0.01, quality );

				final double invScore = ( 1.01 - quality ) * pm.getDistance();// * Math.log10( connected );

				metrics.putIfAbsent( connectedTile, new ErrorMetric() );
				final ErrorMetric em = metrics.get( connectedTile );
				em.sum.add( invScore * pm.getWeight() );
				em.weights.add( pm.getWeight() );
			}

			for ( final Entry< Tile< ? >, ErrorMetric > entry : metrics.entrySet() )
			{
				if ( entry.getValue().weights.getSum() > 0 )
				{
					final double error = entry.getValue().sum.getSum() / entry.getValue().weights.getSum();

					//System.out.println( findGroup( t, map ) + " <> " + findGroup( entry.getKey(), map ) + "=" + error + " (weight=" + entry.getValue().weights.getSum() + ")" );
	
					if ( error > worstInvScore )
					{
						worstInvScore = error;

						worstTile1 = t;
						worstTile2 = entry.getKey();

						System.out.println( "NEW WORST: " + worstInvScore + " between " + findGroup( worstTile1, map ) + " and " + findGroup( worstTile2, map ) );
					}
				}
			}
		}

		if (worstTile1 == null)
		{
			System.err.println( "WARNING: can not remove any more links without disconnecting components" );
			return null;
		}

		worstTile1.removeConnectedTile( worstTile2 );
		worstTile2.removeConnectedTile( worstTile1 );

		final Group<ViewId> groupA = findGroup( worstTile1, map );
		final Group<ViewId> groupB = findGroup( worstTile2, map );

		IOFunctions.println( new Date( System.currentTimeMillis() ) +  ": Removed link from " + groupA + " to " + groupB + " (error="+ worstInvScore + ")");

		return new ValuePair< Group<ViewId>, Group<ViewId> >( groupA, groupB );
	}

	/**
	 * The configuration's tiles in a stable order: by the {@link ViewId}s that map to them,
	 * which is the only identity a {@link Tile} has here. Tiles shared by several views
	 * (grouped solves) appear once, at their first view; any tile the map does not mention
	 * keeps up the rear.
	 */
	private static List< Tile< ? > > orderedTiles( final TileConfiguration tc, final HashMap< ViewId, ? extends Tile< ? > > map )
	{
		final List< ViewId > viewIds = new ArrayList<>( map.keySet() );
		Collections.sort( viewIds );

		final LinkedHashSet< Tile< ? > > ordered = new LinkedHashSet<>();

		for ( final ViewId viewId : viewIds )
		{
			final Tile< ? > tile = map.get( viewId );
			if ( tile != null && tc.getTiles().contains( tile ) )
				ordered.add( tile );
		}

		for ( final Tile< ? > tile : tc.getTiles() )
			ordered.add( tile );

		return new ArrayList<>( ordered );
	}

	public static Group< ViewId > findGroup( final Tile< ? > tile, final HashMap< ViewId, ? extends Tile< ? > > map )
	{
		final HashSet< ViewId > views = new HashSet<>();

		for ( final ViewId viewId : map.keySet() )
			if ( map.get( viewId ) == tile )
				views.add( viewId );

		return new Group<>( views );
	}
}
