##############################################################################
# Classes for constructing redshift distributions.
##############################################################################

from stage import baseStage
import h5py
import os
from astropy.table import Table, hstack
from astropy.coordinates import SkyCoord
import astropy.units as u
import numpy as np
from sklearn.neighbors import NearestNeighbors
import scipy.spatial as spatial


class nzBase(baseStage):
    '''
    Base class for constructing redshift distributions.

    The structure of this class assumes that the n(z)s are constructed with
    the help of a spectroscopic calibration sample, which would indeed be the
    case for the DIR, SOM, and clustering redshift approaches.
    '''
    def __init__(
            self,
            config_file
    ):
        super().__init__(config_file)
        self.field = None
        self.sample = None
        self.data_hsc = None
        self.data_calib = None
        # Calibration catalogue
        self.ztrue_cat = self.config.ztrue_cat
        # Define redshift bin edges and centres
        self.dz = self.config.dz
        self.zbins = np.arange(0., 10. + self.dz, self.dz)
        self.z = (self.zbins[1:] + self.zbins[:-1]) / 2
        self.nz_info = {}

    def load_sample_data(self):
        '''
        Loads the required information from the target sample data.

        Here this is just a placeholder, to be replaced in any subclasses.
        '''
        pass

    def load_calib_data(self):
        '''
        Loads the required information from the calibration data.

        Here this is just a placeholder, to be replaced in any subclasses.
        '''
        pass

    def construct_nzs(self):
        '''
        Constructs the redshift distributions using the loaded data.

        Here this is just a placeholder, to be replaced in any subclasses.
        '''
        pass

    def write_nzs(self):
        '''
        Saves the redshift distributions to an HDF5 file.
        '''
        with h5py.File(self.config.nz_file, 'w') as hf:
            for k in self.nz_info:
                # Create one Group per sample
                gp = hf.create_group(k)
                # Add the n(z) info as Datasets
                gp.create_dataset('z', data=self.z)
                gp.create_dataset('nz', data=self.nz_info[k])

    def run(self):
        '''
        Runs the successive stages to produce the output n(z)s.
        '''
        for samp in self.config.samples:
            self.sample = samp
            self.load_sample_data()
            self.load_calib_data()
            self.construct_nzs()
        self.write_nzs()


class nzDirCosmos(nzBase):
    '''
    Uses the direct calibration (DIR) method to construct n(z)s.

    This approach requires HSC D/UD data in the COSMOS field for galaxies
    which satisfy the quality control cuts used to select the target galaxy
    samples, as well as the COSMOS2020 photometric catalogue (which it uses as
    the 'true' redshift sample).
    '''
    def load_sample_data(self):
        '''
        Loads the required information from the target sample data.

        Namely, this will load and store the coordinates and magnitudes (of the
        specified type) for sources in the desired fields. If the field being
        analysed is actually the combination of multiple fields, it will load
        and combine the data from the individual fields.
        '''
        cf = self.config
        # Columns to include from HSC data
        cols = ['ra', 'dec']
        cols.extend(
            [f'{b}_{cf.mag_type}_mag' for b in cf.bands.all]
        )
        # Check HSC COSMOS data exist
        hsc_cosmos_path = cf.paths.out + 'cosmos/dir_catalogue.hdf5'
        if os.path.exists(hsc_cosmos_path):
            # Load the required data and convert to astropy Table
            with h5py.File(hsc_cosmos_path, 'r') as hf:
                gp = hf[self.sample]
                self.data_hsc = Table(
                    [gp[col][:] for col in cols],
                    names=cols
                )
        else:
            raise FileNotFoundError(
                f'File {hsc_cosmos_path} not found. Download the HSC data by '
                'running whichever query stage was used for the target '
                'sample(s) with `query_cosmos` set to `True` in the config '
                'file, then run the `ingestCosmosDUD` to create this file.'
            )

    def load_calib_data(self):
        '''
        Loads the required information from the calibration data.

        For this stage, the calibration data is the COSMOS2020 photometric
        catalogue. If this has not already been downloaded, it can be retrieved
        from `https://irsa.ipac.caltech.edu/data/COSMOS/tables/cosmos2020/`.
        '''
        cf = self.config
        # Download COSMOS2020 catalogue if it does not exist
        if not os.path.exists(cf.cosmos_cat):
            print(f'File {cf.cosmos_cat} not found. Downloading...')
            os.system(
                f'wget -O - https://irsa.ipac.caltech.edu/data/COSMOS/tables/'
                'cosmos2020/COSMOS2020_CLASSIC_R1_v2.2_p3.fits.gz | gunzip '
                f'> {cf.cosmos_cat}'
            )
        # Load the catalogue and apply quality control cuts if requested
        t_cosmos = Table.read(cf.cosmos_cat)
        if cf.apply_qc_cosmos:
            qc_mask = (t_cosmos['lp_zMinChi2'] > 0.01) & \
                (t_cosmos['lp_zMinChi2'] < 9) & \
                (t_cosmos['lp_type'] == 0.) & \
                (t_cosmos['lp_mass_best'] > 7.5) & \
                (np.maximum(t_cosmos['lp_zPDF_u68'] - t_cosmos['lp_zPDF'],
                            t_cosmos['lp_zPDF'] - t_cosmos['lp_zPDF_l68'])
                    < 0.05 * (1. + t_cosmos['lp_zMinChi2'])) & \
                (t_cosmos['lp_chi2_best'] < t_cosmos['lp_chis']) & \
                (t_cosmos['lp_chi2_best'] / t_cosmos['lp_NbFilt'] < 5) & \
                (np.isnan(t_cosmos['lp_zp_2']))
            t_cosmos = t_cosmos[qc_mask]
        # Keep only required columns
        t_cosmos = t_cosmos['ALPHA_J2000', 'DELTA_J2000', 'lp_zMinChi2']
        self.data_calib = t_cosmos

    def construct_nzs(self):
        '''
        Constructs the redshift distributions using the loaded data.

        Cross-matches the HSC and reference data, then for each matched
        object finds the N nearest neighbours in the 5D HSC apparent magnitude
        space, recording the distance to the most distant neighbour. The
        number of HSC sources within this distance is then coutned and used to
        define weights, which are then applied to the COSMOS redshifts of the
        matched sources during binning to create the n(z)s.
        '''
        cf = self.config

        hsc_data = self.data_hsc
        ref_data = self.data_calib

        hsc_coord = SkyCoord(
            hsc_data['ra'] * u.deg,
            hsc_data['dec'] * u.deg
        )
        ref_coord = SkyCoord(
            ref_data['ALPHA_J2000'],
            ref_data['DELTA_J2000']
        )

        # Get nearest neighbours on celestial sphere
        ref_idx, dist_2d, _ = hsc_coord.match_to_catalog_sky(ref_coord)
        # Identify everything within the tolerance
        matched = dist_2d.degree * 3600. < cf.cross_tol
        ref_idx_matched = ref_idx[matched]
        # Mask the tables and join
        hsc_matched = hsc_data[matched]
        ref_matched = ref_data[ref_idx_matched]
        cat_matched = hstack([hsc_matched, ref_matched])
        # Clear some memory
        del ref_data, hsc_matched, ref_matched

        # Define training and test samples for kNN
        train_sample = np.array(
            [
                np.array(cat_matched[f'{b}_{cf.mag_type}'])
                for b in cf.bands.all
            ]
        ).T
        test_sample = np.array(
            [
                hsc_data[f'{b}_{cf.mag_type}']
                for b in cf.bands.all
            ]
        )

        # Find k nearest neighbours in the 5D HSC magnitude space
        n_nbrs = NearestNeighbors(
            n_neighbors=cf.n_kNN,
            algorithm='kd_tree',
            metric='euclidean'
        ).fit(train_sample)
        # Compute distances to each neighbour
        distances, _ = n_nbrs.kneighbors(train_sample)
        # Find distance to kth-nearest neighbour
        distances = np.amax(distances, axis=1)
        # Count HSC sources within these distances
        tree_NN_lookup = spatial.cKDtree(
            test_sample,
            leaf_size=cf.n_knn * 2
        )
        n_photoz = np.array(
            [
                [
                    len(tree_NN_lookup.query_ball_point(t, d + 1E-6))
                    for t, d in zip(train_sample, distances)
                ]
            ]
        )

        # Compute weights: w = (n_photoz / n_knn) * (n_train / n_test)
        w = (n_photoz / cf.n_knn) * (len(train_sample) / len(test_sample))

        # Construct weighted histograms of redshift (ranges from 0-10)
        nz, _ = np.histogram(
            cat_matched['lp_zMinChi2'],
            self.zbins,
            weights=w,
            density=True
        )
        self.nz_info[self.sample] = nz
