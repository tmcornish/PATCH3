##############################################################################
# Classes for constructing maps from the catalogue data.
##############################################################################

from stage import baseStage
import healpy as hp
import healsparse as hsp
import numpy as np
import h5py
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components


###############################
#          FUNCTIONS          #
###############################

def remove_islands(m, max_size=5):
    '''
    Removes regions of size smaller than the specified threshold.

    Parameters
    ----------
    m: healsparse.HealSparseMap
        Map from which small islands are to be removed.

    max_size: int (5)
        Maximum size (in pixels) of regions to be removed.
    '''
    # Get valid pixels and nside of map
    vpix = m.valid_pixels
    nside = m.nside_sparse

    # Get IDs of the 8 neighbours of each valid pixel
    nbrs = hp.get_all_neighbours(nside, vpix, nest=True)

    # Set up parallel arrays for listing every edge of each valid pixel;
    # a pixel at index rows[k] is a neighbour of the pixel at cols[k]
    rows, cols = [], []
    n = len(vpix)
    # Cycle through each of the 8 neighbours (SW, W, NW, N, NE, E, SE, S)
    for i in range(8):
        nb = nbrs[i]
        # Identify valid neighbours
        pos = np.clip(np.searchsorted(vpix, nb), 0, len(vpix)-1)
        ok = (vpix[pos] == nb)
        rows.append(np.arange(len(vpix))[ok])
        cols.append(pos[ok])
    rows = np.concatenate(rows)
    cols = np.concatenate(cols)

    # Identify connected regions
    graph = coo_matrix((np.ones_like(rows), (rows, cols)), shape=(n, n))
    ncomp, labels = connected_components(graph, directed=False)
    print(f'Found {ncomp} disconnected regions.')

    # Count pixels in each connected region
    sizes = np.bincount(labels)
    print(f'Region sizes (Nside={nside}):')
    for i, s in enumerate(sizes):
        print(f'{i}: {s}')

    # Keep regions above size threshold
    remove = sizes[labels] <= max_size
    m.update_values_pix(vpix[remove], m.sentinel)

    return m


def compute_deltag(Ngal, mask, vpix=None):
    '''
    Computes galaxy overdensity given a map of galaxy counts and
    a mask showing the fractional coverage of each pixel.

    Parameters
    ----------
    Ngal: numpy.ndarray[int] or healsparse.HealSparseMap
        Map of galaxy counts in HEALPix or healsparse format. Pixel
        ordering is assumed to be the same as for `mask`.

    mask: numpy.ndarray[float] or healsparse.HealSparseMap
        Map of galaxy counts in HEALPix or healsparse format. Assumed
        to show the fractional coverage of each pixel, with the same
        ordering as for `Ngal`.

    vpix: numpy.ndarray[int] (None)
        IDs for pixels to be included in the calculation. If None,
        will use pixels in the mask with values greater than 0.

    Returns
    -------
    dg: numpy.ndarray[float]
        Galaxy overdensity parameter in the desired pixels.
    '''
    # Check if pixel IDs have been provieded
    if vpix is None:
        # Check if mask is in HealSparseMap format
        if isinstance(mask, hsp.HealSparseMap):
            vpix = mask.valid_pixels
        # Otherwise, find all pixels > 0
        else:
            (vpix, ) = np.where(mask > 0)
    # Compute mean galaxy density per fully observed pixel
    Nbar = (Ngal[vpix].sum() / mask[vpix].sum())
    # Compute galaxy overdensity in each valid pixel
    dg = (Ngal[vpix] / (Nbar * mask[vpix])) - 1.

    return dg


class mapperBase(baseStage):
    '''
    Base class for constructing maps from catalogue data.
    '''
    def __init__(
            self,
            config_file
    ):
        super().__init__(config_file)
        self.nside = self.config.nside
        self.nside_cover = self.config.nside_coverage
        self.data = {}
        self.pix_data = None
        self.maps = {}
        self.vpix = None
        self.field = None
        self.combine_fields = self.config.combine_fields

    def compute_statistic(
        self,
        pix_data,
        data=None,
        operation='binary',
        pix_comp=None,
        Nmin=0
    ):
        '''
        Creates a map showing the chosen summary statistic for some data.

        Parameters
        ----------
        pix_data: numpy.ndarray[int]
            Array of pixel IDs corresponding to the data being summarised.

        data: numpy.ndarray (None)
            Array of values corresponding to each pixel ID. Can be None if
            `operation` is 'count' or 'binary'.

        operation: str ('binary')
            Summary statistic to be mapped. Can be one of the following:
            - 'binary' (pixels are 1 if occupied and 0 otherwise)
            - 'count' (pixels display the number of sources within)
            - 'mean' (pixels display the mean of the data within)
            - 'std' (pixels display the standard deviation of the data within)

        pix_comp: numpy.ndarray[int] (None)
            Pixels in which the statistic is to be computed. If None, will
            compute the statistic for all pixels containing at least `Nmin`
            sources.

        Nmin: int (0)
            Minimum number of sources required for the summary statistic to be
            computed. Only relevant if `pix_comp` is not None, in which case
            pixels with fewer than `Nmin` sources have their values derived by
            interpolating neighbouring pixels.

        Returns
        -------
        m: healsparse.HealSparseMap
            Map displaying the desired summary statistic in each pixel.
        '''
        # Check operation is compatible if data is None
        if data is None and operation not in ['binary', 'count']:
            raise ValueError(
                '`operation` must be either "binary" or "count" if `data` is '
                'set to `None`.'
            )

        # Define dtype of map based on summary statistic
        if operation == 'binary':
            dt = np.int8
        elif operation == 'count':
            dt = np.int32
        else:
            dt = np.float64

        # Construct empty map
        m = hsp.HealSparseMap.make_empty(
            self.nside_cover,
            self.nside,
            dt
        )

        # Remove any pixels where data is NaN
        if data is not None:
            keep = ~np.isnan(data)
            data = data[keep]
            pix_data = pix_data[keep]

        # Use pix_data as pix_comp if None provided
        if pix_comp is None:
            pix_comp = np.unique(pix_data)

        # Count sources in each pixel
        pmax = np.max(pix_comp)
        N = np.bincount(pix_data, minlength=pmax)[pix_comp]
        occupied = N > 0
        Nocc = N[occupied]

        # If operation is 'count', fill map with counts
        if operation == 'count':
            m[pix_comp] = N.astype(np.int32)

        # If 'binary', identify which pixels actually contain sources
        elif operation == 'binary':
            m[pix_comp[~occupied]] = 0
            m[pix_comp[occupied]] = 1

        # Otherwise, additional steps are required
        else:
            # Calculate sum of the data in each pixel
            dsum = np.bincount(
                pix_data,
                weights=data,
                minlength=pmax
            )[pix_comp]
            # Calculate mean in occupied pixels
            dmean = dsum[occupied] / Nocc

            # Populate map if operation is 'mean'
            if operation == 'mean':
                m[pix_comp[occupied]] = dmean

            # Otherwise, move on to computing the standard deviation
            else:
                # Compute sum of the data squared in each pixel
                dsqsum = np.bincount(
                    pix_data,
                    weights=data*data,
                    minlength=pmax
                )[pix_comp]
                # Compute mean of squared data
                dsqmean = dsqsum[occupied] / Nocc
                # Compute variance
                dvar = dsqmean + (Nocc - 2) * dmean * dmean
                # Set negative variance (from rounding errors) to 0
                dvar[dvar < 0.] = 0.
                # Square root to get standard deviation
                dstd = np.sqrt(dvar)
                m[pix_comp[occupied]] = dstd

        # Identify pixels with counts below the threshold
        pix_few = pix_comp[N < Nmin]
        if len(pix_few) > 0:
            # Get the coordinates of these pixels
            ra_few, dec_few = hp.pix2ang(
                self.nside,
                pix_few,
                nest=True,
                lonlat=True
            )
            # Use nearest-neighbour interpolation to set pixel values
            vals_interp = m.interpolate_pos(
                ra_few,
                dec_few,
                lonlat=True,
                allow_partial=True
            )
            m[pix_few] = vals_interp

        return m

    def build_maps(self):
        '''
        Constructs the maps required of this stage and stores them.

        Here this is just a placeholder; it will be defined for each subclass.
        '''
        pass

    def write_maps(self):
        '''
        Writes the maps to their target files.
        '''
        for name, map_main in self.maps.items():
            # If a dictionary of maps, save to single file using recarray
            if isinstance(map_main, dict):
                # Retrieve map names and dtypes
                dts = [
                    (label, m.dtype) for label, m in map_main.items()
                ]
                primary = dts[0][0]
                # Construct empty recarray
                map_out = hsp.HealSparseMap.make_empty(
                    self.nside_cover,
                    self.nside,
                    dtype=dts,
                    primary=primary
                )
                # Initialise pixels and fill them in
                map_out.update_values_pix(
                    self.vpix,
                    np.rec.fromarrays(
                        [m[self.vpix] for m in map_main.values()],
                        dtype=dts
                    )
                )
            # Otherwise, output is a single map
            else:
                map_out = map_main

            # Save to file
            path_out = self.config.paths.out + self.field + '/maps/'
            outfile = f'{path_out}{name}.hsp'
            map_out.write(outfile, clobber=True)

    def combine_maps(self):
        '''
        Combines maps from each individual HSC field and writes to files.
        '''
        for name in self.maps:
            # Load the maps from each field
            maps = [
                hsp.HealSparseMap.read(
                    f'{self.config.paths.out}{fd}/maps/'
                    f'{name}.hsp'
                ) for fd in self.config.fields
            ]
            # Check if the maps are recarrays of multiple maps
            dt = maps[0].dtype
            ndt = len(dt)
            if ndt > 0:
                # Cycle through individual maps and combine from each field
                unions_indiv = [
                    hsp.operations.max_union(
                        [m[m.dtype.names[i]] for m in maps]
                    ) for i in range(ndt)
                ]
                # Initialise empty map recarray
                union = hsp.HealSparseMap.make_empty(
                    self.nside_cover,
                    self.nside,
                    dtype=dt,
                    primary=dt.names[0]
                )
                # Fill in values
                vpix_all = unions_indiv[0].valid_pixels
                union.update_values_pix(
                    vpix_all,
                    np.rec.fromarrays(
                        [m[vpix_all] for m in unions_indiv],
                        dtype=dt
                    )
                )
            else:
                union = hsp.operations.max_union(maps)

            # Write to file
            path_out = self.config.paths.out + 'combined/maps/'
            outfile = f'{path_out}{name}.hsp'
            union.write(outfile, clobber=True)

    def run(self):
        '''
        Runs the successive stages to produce the output maps.
        '''
        for fd in self.config.fields:
            self.field = fd
            self.build_maps()
            self.write_maps()

        if self.combine_fields and len(self.config.fields) > 1:
            self.combine_maps()


class mapperDust(mapperBase):
    '''
    Constructs maps of dust attenuation using the catalogues.
    '''
    def build_maps(self):
        '''
        Constructs the maps required of this stage and stores them.
        '''
        cf = self.config
        # Load dust attenuation catalogue for this field
        cat = f'{cf.paths.out}{self.field}/dust_attenuations.hdf5'
        with h5py.File(cat, 'r') as hf:
            # Pixels corresponding to each source
            pix_data = hp.ang2pix(
                self.nside,
                hf['ra'][:],
                hf['dec'][:],
                lonlat=True,
                nest=True
            )
            # Dust attenuation at position of each source
            for b in cf.bands.all:
                data = hf[f'a_{b}'][:]
                map_name = f'sp_maps/dust_{b}_nside{self.nside}'
                self.maps[map_name] = self.compute_statistic(
                    pix_data,
                    data,
                    operation='mean'
                )


class mapperDepth(mapperBase):
    '''
    Constructs maps of N-sigma depth based on stellar flux uncertainties.
    '''
    def build_maps(self):
        '''
        Constructs the maps required of this stage and stores them.
        '''
        cf = self.config
        # Load stellar fluxerr catalogue for this field
        cat = f'{cf.paths.out}{self.field}/'\
              'star_catalogue_for_depth_map.hdf5'

        with h5py.File(cat, 'r') as hf:
            # Pixels corresponding to each source
            pix_data = hp.ang2pix(
                self.nside,
                hf['ra'][:],
                hf['dec'][:],
                lonlat=True,
                nest=True
            )
            # Depth in each band based on stellar fluxerrs
            for b in cf.bands.all:
                data = hf[f'{b}_{cf.mag_type}_fluxerr'][:] * cf.Nsig
                # Remove sources with zero fluxerr
                nonzero = data > 0.
                # N-sigma flux map
                m = self.compute_statistic(
                    pix_data[nonzero],
                    data[nonzero],
                    operation='mean',
                    Nmin=cf.Nmin
                )
                # Convert to magnitudes
                map_name = f'depth_{b}_nside{self.nside}'
                vpix = m.valid_pixels
                m[vpix] = -2.5 * np.log10(m[vpix] * 10. ** (-9.)) + 8.9
                self.maps[map_name] = m


class mapperMaskedFrac(mapperBase):
    '''
    Constructs a map of the masked fraction, accounting for selected flags.
    '''
    def build_maps(self):
        '''
        Constructs the maps required for this stage and stores them.

        Requires that high-resolution maps first be made via the
        decasuCoverage stage.
        '''
        cf = self.config
        path_out = f'{cf.paths.out}{self.field}/'
        path_maps = f'{path_out}maps/'
        # Load the high-res coverage maps for each band
        covmaps = [
            hsp.HealSparseMap.read(
                f'{path_maps}decasu_nside{cf.nside_covmap}_{b}'
                '_coverage_sum.hsp'
            )
            for b in cf.bands.all
        ]
        # Find the intersection of all bands
        covmaps = hsp.and_intersection(covmaps)
        # Convert into integer map of 1s and 0s
        footprint = hsp.HealSparseMap.make_empty(
            self.nside_cover,
            cf.nside_covmap,
            dtype=np.uint8,
            sentinel=0
        )
        footprint[covmaps.valid_pixels] = 1
        # Save high-res footprint?
        if cf.save_hi_res_fp:
            map_name = f'footprint_nside{cf.nside_covmap}'
            self.maps[map_name] = footprint

        # Initialise recarray map at desired resolution
        dt = [(samp, float) for samp in cf.cuts]
        covfrac = hsp.HealSparseMap.make_empty(
            self.nside_cover,
            self.nside,
            dtype=dt,
            primary=dt[0][0]
        )
        ipix = hp.ang2pix(
            self.nside,
            *hp.pix2ang(
                cf.nside_covmap,
                covmaps.valid_pixels,
                nest=True
            ),
            nest=True
        )
        self.vpix = np.unique(ipix)
        covfrac[self.vpix] = np.zeros(len(self.vpix), dtype=dt)

        # Load flag data
        flags_file = f'{path_out}flags.hdf5'
        with h5py.File(flags_file, 'r') as hf:
            # Get position info
            ra = hf['ra'][:]
            dec = hf['dec'][:]

            pix = hp.ang2pix(
                cf.nside_covmap,
                ra,
                dec,
                lonlat=True,
                nest=True
            )

            for samp in cf.cuts:
                # Find pixels containing any flagged sources
                remove = np.zeros_like(pix, dtype=bool)
                for fl in self._parse_flags(samp):
                    if 'inputcount_value' in fl:
                        b = fl[0]
                        remove += hf[fl][:] < cf.icvalue[b]
                    else:
                        remove += hf[fl][:]

                if cf.strict:
                    # Get unique pixel IDs
                    remove = np.unique(pix[remove])
                else:
                    # Remove pixels if >= half sources are flagged
                    Npix = hp.nside2npix(cf.nside_covmap)

                    n_tot = np.bincount(
                        pix,
                        minlength=Npix
                    )[self.vpix]

                    n_bad = np.bincount(
                        pix,
                        minlength=Npix
                    )[self.vpix]

                    remove = self.vpix[(n_bad / n_tot) >= 0.5]

                # Construct high-res binary mask
                mask_hi_res = footprint.copy()
                mask_hi_res[remove] = 0

                # Remove any isolated regions below a certain size
                if cf.Npix_min > 0:
                    mask_hi_res = remove_islands(mask_hi_res, cf.Npix_min)

                # Save this high-res binary mask (healsparse format)?
                if cf.save_hi_res_bm:
                    map_name = f'binary_mask_nside{cf.nside_covmap}'
                    self.maps[map_name] = mask_hi_res

                # Convert to HEALPix before degrading
                mask_hi_res = mask_hi_res.generate_healpix_map()
                mask_hi_res[mask_hi_res == hp.UNSEEN] = 0

                # Degrade to analysis resolution
                mask_lo_res = hp.ud_grade(
                    mask_hi_res,
                    self.nside,
                    order_in='NEST',
                    order_out='NEST',
                    dtype=float
                )

                # Convert to HealSparse
                npix = hp.nside2npix(self.nside)
                vpix = np.arange(npix)[mask_lo_res > 0]
                covfrac[samp][vpix] = mask_lo_res[vpix]

        # Store map for writing
        map_name = f'masked_frac_nside{self.nside}'
        self.maps[map_name] = covfrac

    def _parse_flags(self, samp):
        '''
        Converts flag info from the config into a list.
        '''
        cuts = self.config.cuts[samp]['flags_mask']
        flags = [
            f'{b}_{fl}'
            for fl in cuts
            for b in cuts[fl]
        ]
        return flags


class mapperMask(mapperBase):
    '''
    Constructs a mask defining the survey geometry.
    '''
    def build_maps(self):
        '''
        Constructs the maps required of this stage and stores them.

        Requires that a high-resolution coverage map following ingredients
        from previous stages:
        - masked fraction map (mapperMaskedFrac)
        - depth map (mapperDepth)
        '''
        import os

        cf = self.config
        path_out = cf.paths.out
        path_fd = f'{path_out}{self.field}/'
        path_maps = f'{path_fd}maps/'

        # Load the masked fraction map(s)
        masked_frac = hsp.HealSparseMap.read(
            f'{path_maps}masked_frac_nside{self.nside}.hsp'
        )

        # Create directory for interim masked products if required
        path_interim = 'interim_masks/'
        if cf.save_interim and not os.path.exists(path_maps + path_interim):
            os.system(f'mkdir -p {path_maps + path_interim}')
        # Ensure similar directory exists for combined maps
        path_inter_comb = f'{path_out}combined/maps/{path_interim}/'
        if (
            cf.save_interim
            and cf.combine_fields
            and not os.path.exists(path_inter_comb)
        ):
            os.system(f'mkdir -p {path_inter_comb}')

        # Set to 0 any pixels below the threshold fractional coverage
        mask = masked_frac.copy()
        vpix = mask.valid_pixels
        for samp in mask.dtype.names:
            badpix = vpix[mask[samp][vpix] < cf.fcov_min]
            mask[samp][badpix] = 0.
        if cf.save_interim:
            map_name = f'mask_basic_nside{self.nside}'
            self.maps[f'{path_interim}{map_name}'] = mask.copy()

        # Remove pixels below a certain depth in the specified band(s)
        depth_bin = np.ones(
            hp.nside2npix(self.nside),
            dtype=[(samp, int) for samp in mask.dtype.names]
        )
        for samp in cf.depth_cuts:
            for b in cf.depth_cuts[samp]:
                depth_map = hsp.HealSparseMap.read(
                    f'{path_maps}depth_{b}_nside{self.nside}.hsp'
                )
                badpix = vpix[depth_map[vpix] < cf.depth_cuts[b]]
                mask[samp][badpix] = 0.

                # Update binarised map of depth cuts
                depth_bin[samp] *= depth_map[:] >= cf.depth_cuts[b]

        if cf.save_interim:
            map_name += '_depthcut'
            self.maps[f'{path_interim}{map_name}'] = mask.copy()

        # Smooth the binarised depth map and use to mask edges
        if cf.smooth_depth:
            r = np.radians(cf.r_smooth_depth)
            t = cf.t_smooth_depth
            for samp in mask.dtype.names:
                d = hp.smoothing(depth_bin[samp], r, nest=True)
                vpix_remove = vpix[np.where(d[vpix] < t)[0]]
                mask[samp][vpix_remove] = 0.
            if cf.save_interim:
                r_str = f'{r:.1f}'.replace('.', 'p')
                map_name += f'_smoothdepth{r_str}'
                self.maps[f'{path_interim}{map_name}'] = mask.copy()

        # Smooth the fractional coverage map and use to mask edges
        if cf.smooth_fcov:
            r = np.radians(cf.r_smooth_fcov)
            t = cf.t_smooth_fcov
            for samp in mask.dtype.names:
                fcov_smooth = masked_frac[samp]
                fcov_smooth = fcov_smooth.generate_healpix_map(nest=False)
                fcov_smooth[fcov_smooth < 0.] = 0.
                fcov_smooth = hp.smoothing(fcov_smooth, r, nest=True)
                vpix_remove = vpix[np.where(depth_bin[samp][vpix] < t)[0]]
                mask[samp][vpix_remove] = 0.
            if cf.save_interim:
                r_str = f'{r:.1f}'.replace('.', 'p')
                map_name += f'_smoothfcov{r_str}'
                self.maps[f'{path_interim}{map_name}'] = mask.copy()

        # Save final version of mask
        map_name = f'mask_nside{self.nside}'
        self.maps[map_name] = mask


class mapperGalaxyCounts(mapperBase):
    '''
    Constructs maps of galaxy counts for each sample.

    Galaxies are counted regardless of whether or not they reside in
    unmasked pixels; the mask gets considered later when constructing
    galaxy overdensity maps. Results from all samples are stored in a
    single HealSparse file.
    '''
    def build_maps(self):
        '''
        Constructs the maps required of this stage and stores them.
        '''
        cf = self.config

        pixels = []
        counts = []
        dtypes = []
        samples = []

        # Load galaxy catalogue for this field
        cat = f'{cf.paths.out}{self.field}/galaxy_catalogue.hdf5'

        with h5py.File(cat, 'r') as hf:
            # Cycle through samples
            for s in hf.keys():
                gp = hf[s]
                # Pixels corresponding to each source
                pix_data = hp.ang2pix(
                    self.nside,
                    gp['ra'][:],
                    gp['dec'][:],
                    lonlat=True,
                    nest=True
                )
                # Galaxy counts map
                m_counts = self.compute_statistic(
                    pix_data,
                    operation='count'
                )
                vpix = m_counts.valid_pixels
                pixels.append(vpix)
                counts.append(m_counts[vpix])
                dtypes.append((s, np.int32))
                samples.append(s)

        # Construct empty recarray map
        m_all = hsp.HealSparseMap.make_empty(
            self.nside_cover,
            self.nside,
            dtypes,
            primary=dtypes[0][0]
        )

        # Find set of pixels containing galaxies in *any* sample
        pix_all = np.unique(np.concatenate(pixels))
        # Initialise these to 0
        m_all[pix_all] = np.zeros(len(pix_all), dtype=dtypes)
        # Now occupy with counts for each sample
        for i, s in enumerate(samples):
            m_all[s][pixels[i]] = counts[i]

        # Store map for writing
        map_name = f'ngal_nside{self.nside}'
        self.maps[map_name] = m_all


class mapperGalaxyDensity(mapperBase):
    '''
    Constructs maps of galaxy overdensity (delta_g) for each sample.

    Requires that the mask and maps of the galaxy counts (`mapperMask`
    and `mapperGalaxyCounts`, respectively) have been created.
    '''
    def build_maps(self):
        '''
        Constructs the maps required of this stage and stores them.
        '''
        cf = self.config

        # Load the survey mask
        mask = hsp.HealSparseMap.read(
            f'{cf.paths.out}{self.field}/maps/mask_nside{self.nside}.hsp'
        )

        # Load the galaxy counts
        Ngal = hsp.HealSparseMap.read(
            f'{cf.paths.out}{self.field}/maps/ngal_nside{self.nside}.hsp'
        )

        m_deltag = self.make_deltag_maps(Ngal, mask)

        # Store map for writing
        map_name = f'deltag_nside{self.nside}'
        self.maps[map_name] = m_deltag

    def combine_maps(self):
        '''
        Combines maps from each individual HSC field and writes to files.

        For galaxy overdensity maps, one can either compute delta_g in each
        field (as done in `build_maps()`), in which case these can be combined
        as normal, or one can recompute delta_g considering galaxies in all
        fields simultaneously. Both options are allowed here, with the option
        to switch between them set by the `separate_deltag` config parameter:
        if `separate_deltag` is True, the delta_g maps from each field will be
        combined as normal; otherwise, delta_g will be recomputed.
        '''
        cf = self.config
        if cf.separate_deltag:
            PATH_MAPS = f'{cf.paths.out}{self.field}/maps/'

            # Load the mask for the combined field
            try:
                mask = hsp.HealSparseMap.read(
                    f'{PATH_MAPS}mask_nside{self.nside}.hsp'
                )
            except OSError:
                print(
                    'No mask found for combined footprint. Run `mapperMask` '
                    'with `fields` set to `[all]` in the config file and try '
                    'again.'
                )

            # Load the galaxy counts map for the combined field
            try:
                Ngal = hsp.HealSparseMap.read(
                    f'{PATH_MAPS}ngal_nside{self.nside}.hsp'
                )
            except OSError:
                print(
                    'No galaxy counts map found for combined footprint. Run '
                    '`mapperGalaxyCounts` with `fields` set to `[all]` in the '
                    'config file and try again.'
                )

            m_deltag = self.make_deltag_maps(Ngal, mask)
            m_deltag.write(
                f'{PATH_MAPS}deltag_nside{self.nside}.hsp',
                clobber=True
            )
        else:
            super().combine_maps()

    def make_deltag_maps(self, Ngal, mask):
        '''
        Constructs maps of galaxy overdensity for each sample.

        Parameters
        ----------
        Ngal: healsparse.HealSparseMap
            Recarray map containing galaxy counts for each sample.

        mask: healsparse.HealSparseMap
            Mask showing the fractional coverage of each pixel.
        '''
        # Get valid pixels from mask
        vpix = mask.valid_pixels

        # Initialise delta_g maps
        dtypes = [(n, float) for n in Ngal.dtype.names]
        m_deltag = hsp.HealSparseMap.make_empty(
            self.nside_cover,
            self.nside,
            dtype=dtypes,
            primary=dtypes[0][0]
        )
        m_deltag[vpix] = np.zeros(len(vpix), dtypes)

        # Compute delta_g for each sample
        for name in Ngal.dtype.names:
            ng = Ngal[name]
            if name in mask.dtype.names:
                mask_name = name
            else:
                mask_name = 'all'
            m_deltag[name][vpix] = compute_deltag(ng, mask[mask_name], vpix)

        return m_deltag
