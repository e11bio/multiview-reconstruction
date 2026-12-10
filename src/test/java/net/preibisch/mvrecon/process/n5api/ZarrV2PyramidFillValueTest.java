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
package net.preibisch.mvrecon.process.n5api;

import static org.junit.jupiter.api.Assertions.assertTrue;

import java.nio.file.Files;
import java.nio.file.Path;

import org.janelia.saalfeldlab.n5.DataType;
import org.janelia.saalfeldlab.n5.N5Writer;
import org.janelia.saalfeldlab.n5.RawCompression;
import org.janelia.saalfeldlab.n5.universe.StorageFormat;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import com.google.gson.JsonElement;
import com.google.gson.JsonParser;

import util.URITools;

/**
 * Every level of a zarr v2 pyramid says fill_value 0 (e11bio, pp-i51n4.1).
 * <p>
 * Fusion skips a block that no view overlaps, so a render with empty regions has missing chunks, and a zarr v2 reader
 * fills a missing chunk from the array's fill_value. With fill_value null, zarr-python 2 fills nothing and the region
 * reads as whatever memory held. n5-zarr 2 writes a v2 array's fill_value from the dataset's default value, which n5 4
 * leaves null unless it is given one; the n5-zarr of multiview-reconstruction 8 wrote 0.
 */
public class ZarrV2PyramidFillValueTest
{
	@Test
	public void eachLevelOfAZarrV2PyramidSaysFillValueZero( @TempDir final Path dir ) throws Exception
	{
		final Path container = dir.resolve( "render.ome.zarr" );

		// opened as BigStitcher-Spark's create-container opens it for -s ZARR2
		try ( final N5Writer writer = URITools.instantiateN5Writer( StorageFormat.ZARR2, container.toUri() ) )
		{
			N5ApiTools.setupMultiResolutionPyramid(
					writer, level -> "s" + level, DataType.UINT8, new long[] { 64, 64, 32 }, new RawCompression(),
					new int[] { 32, 32, 16 }, new int[][] { { 1, 1, 1 }, { 2, 2, 1 } }, false, null );
		}

		for ( final String level : new String[] { "s0", "s1" } )
		{
			final JsonElement fill = JsonParser.parseString( Files.readString( container.resolve( level ).resolve( ".zarray" ) ) )
					.getAsJsonObject().get( "fill_value" );
			assertTrue(
					fill != null && fill.isJsonPrimitive() && fill.getAsDouble() == 0,
					"a zarr v2 level's fill_value is not 0: " + level + " says " + fill );
		}
	}
}
