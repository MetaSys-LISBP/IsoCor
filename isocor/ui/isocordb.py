from collections import defaultdict
import pandas as pd
from ..file_io import read_dataframe
from pathlib import Path
from os.path import expanduser
import isocor as hr
from decimal import Decimal
import shutil
import numpy as np
# import pkg_resources


def legacy_results_frame(indices, values):
    """Assemble the historical result table once, preserving its row order."""
    if not values:
        return pd.DataFrame()
    names = ['sample', 'metabolite', 'derivative', 'isotopologue', 'isotopic_inchi']
    columns = ['area', 'corrected_area', 'isotopologue_fraction', 'residuum', 'mean_enrichment']
    return pd.DataFrame(values, index=pd.MultiIndex.from_tuples(indices, names=names),
                        columns=columns)


class EnvComputing(object):
    """Share methods for interfaces"""

    def __init__(self, home=expanduser('~')):
        self.formulas_code = list(hr.HighResMetaboliteCorrector.RES_FORMULAS)
        self.formulas_code = self._putfirst(self.formulas_code, 'orbitrap')
        # initialize paths
        self.home = Path(home)
        self.default_db = Path(self.home, 'isocordb')
        self.db_path = self.default_db
        # The packaged database files are installed alongside the Python modules.
        self.example_db = Path(__file__).resolve().parents[1] / 'data'

    def initializeDB(self):
        # if db files don't exist, copy the example folder
        if self.default_db.is_dir():
            for i in ["Isotopes.dat", "Metabolites.dat", "Derivatives.dat"]:
                if not Path(self.default_db, i).is_file():
                    shutil.copy(Path(self.example_db, i), self.default_db)
        else:
            self.default_db.mkdir(parents=True, exist_ok=True)
            for i in ("Isotopes.dat", "Metabolites.dat", "Derivatives.dat"):
                shutil.copy(Path(self.example_db, i), self.default_db)

    def initializeEnv(self):
        self.home = self.home

    def _putfirst(self, mylist, myelement):
        """return mylist with myelement as first position if is in"""
        if myelement in mylist:
            mylist.pop(mylist.index(myelement))
            mylist.insert(0, myelement)
        return mylist

    def _makeIsotopesDict(self, df):
        gb = df.groupby('element')
        d = {}
        for g in gb.groups:
            dg = gb.get_group(g).sort_values(by='mass').to_dict('list')
            e = dg.pop('element')[0]
            d[e] = dg
        return d

    def _stripColNames(self, df):
        df.rename(columns=lambda x: x.strip())

    def _stripCol(self, df, listcolumns):
        for col in listcolumns:
            df[col] = df[col].str.strip()

    def registerIsopotes(self, isotopesfile=Path("Isotopes.dat")):
        if not isotopesfile.is_file():
            raise ValueError(
                "Isotopes database not found in:\n'{}'.".format(isotopesfile))
        try:
            self.dfIsotopes = read_dataframe(isotopesfile, na_values=[''])
        except Exception as err:
            raise ValueError("An unknown error has occurred opening the isotopes database ('{}').\n\nPlease check this file (details on the expected format can be found in the documentation), correct the issue and rerun IsoCor.\n\nTraceback for debugging:\n{}".format(isotopesfile, err))
        for i in ['element', 'mass', 'abundance']:
            if i not in self.dfIsotopes.columns:
                raise ValueError("Column '{}' not found in the isotopes database ('{}').".format(i, isotopesfile))
        # check data types to return an explicit error
        if self.dfIsotopes.empty:
            raise ValueError("The isotopes database ('{}') is empty.".format(isotopesfile))
        for i, item in enumerate(self.dfIsotopes['element']):
            if pd.isna(item):
                raise ValueError("Error in the isotopes database ('{}') at line {}:\nelement is not provided".format(isotopesfile, i+2))
        for i, item in enumerate(self.dfIsotopes['mass']):
            if pd.isna(item):
                raise ValueError("Error in the isotopes database ('{}') at line {}:\nmass is not provided".format(isotopesfile, i+2))
            try:
                Decimal(item)
            except:
                raise ValueError("Error in the isotopes database ('{}') at line {}:\nmass={!r}".format(isotopesfile, i+2, item))
        for i, item in enumerate(self.dfIsotopes['abundance']):
            if pd.isna(item):
                raise ValueError("Error in the isotopes database ('{}') at line {}:\nabundance is not provided".format(isotopesfile, i+2, item))
            try:
                np.float64(item)
            except:
                raise ValueError("Error in the isotopes database ('{}') at line {}:\nabundance={!r}".format(isotopesfile, i+2, item))
        # reload file
        self.dfIsotopes = read_dataframe(isotopesfile, converters={'mass': Decimal, 'abundance': np.float64})
        self._stripColNames(self.dfIsotopes)
        self._stripCol(self.dfIsotopes, ['element', ])
        self.dictIsotopes = self._makeIsotopesDict(self.dfIsotopes)
        self.dfIsotopes['isotope'] = self.dfIsotopes.mass.apply(round)
        self.dfIsotopes['name'] = self.dfIsotopes['isotope'].map(
            str) + self.dfIsotopes['element']

    def registerDerivativesDB(self, derivativesfile=Path("Derivatives.dat")):
        if not derivativesfile.is_file():
            raise ValueError(
                "Derivatives database not found in:\n'{}'.".format(derivativesfile))
        try:
            self.dfDerivatives = read_dataframe(derivativesfile, delimiter='\t')
        except Exception as err:
            raise ValueError("An unknown error has occurred opening the derivatives database ('{}').\n\nPlease check this file (details on the expected format can be found in the documentation) and correct the issue.\n\nTraceback for debugging:\n{}".format(derivativesfile, err))
        for i in ['name', 'formula']:
            if i not in self.dfDerivatives.columns:
                raise ValueError("Column '{}' not found in the derivatives database ('{}').".format(i, derivativesfile))
        self._stripColNames(self.dfDerivatives)
        self._stripCol(self.dfDerivatives, ['name', 'formula'])

    def registerMetabolitesDB(self, metabolitesfile=Path("Metabolites.dat")):
        if not metabolitesfile.is_file():
            raise ValueError(
                "Metabolites database not found in:\n'{}'.".format(metabolitesfile))
        try:
            self.dfMetabolites = read_dataframe(metabolitesfile, delimiter='\t', converters={'charge': str, 'inchi': str})
        except Exception as err:
            raise ValueError("An unknown error has occurred opening the metabolites database ('{}').\n\nPlease check this file (details on the expected format can be found in the documentation) and correct the issue.\n\nTraceback for debugging:\n{}".format(metabolitesfile, err))
        for i in ['name', 'formula', 'charge']:
            if i not in self.dfMetabolites.columns:
                raise ValueError("Column '{}' not found in the metabolites database ('{}').".format(i, metabolitesfile))
        self._stripColNames(self.dfMetabolites)
        if 'inchi' in self.dfMetabolites.columns:
            self._stripCol(self.dfMetabolites, ['name', 'formula', 'charge', 'inchi'])
        else:
            self._stripCol(self.dfMetabolites, ['name', 'formula', 'charge'])

    def registerDatafile(self, datafile=Path("mydata.tsv"), useformula=True):
        if not Path(datafile).is_file():
            raise ValueError("No measurements file selected.")
        try:
            self.dfDatafile = read_dataframe(datafile, delimiter='\t', keep_default_na=False, dtype={'area': str, 'isotopologue': str})
        except Exception as err:
            raise ValueError("An unknown error has occurred opening the measurements file ('{}').\n\nPlease check this file (details on the expected format can be found in the documentation) and correct the issue.\n\nTraceback for debugging:\n{}".format(datafile, err))
        tocheck = ['sample', 'metabolite', 'derivative', 'area', 'isotopologue']
        if not useformula:
            tocheck.append('resolution')
        for i in tocheck:
            if i not in self.dfDatafile.columns:
                raise ValueError("Column '{}' not found in the measurements file ('{}').".format(i, datafile))
        # Ignore fully empty spreadsheet rows, including rows containing
        # only tabs and whitespace. Keep partially populated rows for validation.
        blank_sample = self.dfDatafile['sample'].astype(str).str.strip().eq("")
        if blank_sample.any():
            candidates = self.dfDatafile.loc[blank_sample]
            empty = candidates.apply(
                lambda column: column.astype(str).str.strip().eq("")).all(axis=1)
            self.dfDatafile = self.dfDatafile.drop(index=empty.index[empty])
        # Keep raw indices and areas until the sample is checked. Casting
        # the entire column to int would silently truncate 1.5 to 1, and
        # rejecting a malformed value here would prevent processing good samples.
        self.dfDatafile[['sample']] = self.dfDatafile[['sample']].astype(str)
        self.dfDatafile[['metabolite']] = self.dfDatafile[['metabolite']].astype(str)
        self.dfDatafile[['derivative']] = self.dfDatafile[['derivative']].astype(str)
        if not useformula:
            for i, item in self.dfDatafile['resolution'].items():
                try:
                    int(item)
                except:
                    raise ValueError("Error in measurements file ('{}') at line {}:\nresolution={!r}".format(datafile, i+2, item))
            self.dfDatafile[['resolution']] = self.dfDatafile[['resolution']].astype(str)

        self.dfDatafile['derivative'] = self.dfDatafile['derivative'].fillna('')
        if self.dfDatafile.empty:
            raise ValueError("Measurements file ('{}') is empty.".format(datafile))
        self._stripColNames(self.dfDatafile)

        for name in ("sample", "metabolite"):
            missing = self.dfDatafile[name].str.strip().eq("")
            if missing.any():
                line = self.dfDatafile.index[missing][0] + 2
                raise ValueError(f"Missing {name} in measurements file at line {line}.")
        if useformula:
            self._stripCol(self.dfDatafile, ['sample', 'derivative', 'metabolite'])
            self._groupbyDatafile = self.dfDatafile.groupby(
                by=['metabolite', 'derivative', 'sample'])
        else:
            self._stripCol(self.dfDatafile, ['sample', 'metabolite', 'derivative', 'resolution'])
            self._groupbyDatafile = self.dfDatafile.groupby(
                by=['metabolite', 'derivative', 'resolution', 'sample'])
        # Index sample groups by ion once. The keys have the same ordering
        # as the original sorted groupby iteration, without scanning other
        # metabolites whenever a data series is requested.
        self._data_series_keys = defaultdict(list)
        for key in self._groupbyDatafile.indices:
            self._data_series_keys[key[:-1]].append(key)

    def getLabelsList(self, useformula):
        if useformula:
            return [tuple(i) for i in self.dfDatafile[['metabolite', 'derivative']].drop_duplicates().values]
        else:
            return [tuple(i) for i in self.dfDatafile[['metabolite', 'derivative', 'resolution']].drop_duplicates().values]

    def getSamplesList(self):
        return [tuple(i) for i in self.dfDatafile[['sample']].drop_duplicates().values]

    def getMetaboliteFormula(self, name):
        try:
            formula = self.dfMetabolites[self.dfMetabolites['name'] == name]['formula'].values[0]
        except:
            raise ValueError(
                "No formula provided in 'Metabolites.dat' for metabolite '{}'.".format(name))
        if pd.isna(formula):
            raise ValueError("No formula provided in 'Metabolites.dat' for metabolite '{}'.".format(name))
        return formula

    def getMetaboliteCharge(self, name):
        try:
            charge = int(self.dfMetabolites[self.dfMetabolites['name'] == name]['charge'].values[0])
        except:
            raise ValueError(
                "No charge provided in 'Metabolites.dat' for metabolite '{}'.".format(name))
        if charge == 0:
            raise ValueError("Charge should not be 0 in 'Metabolites.dat' for metabolite '{}'.".format(name))
        return charge

    def getMetaboliteInChI(self, name):
        try:
            inchi = str(self.dfMetabolites[self.dfMetabolites['name'] == name]['inchi'].values[0])
        except:
            inchi = None
        return inchi

    def getDerivativeFormula(self, name):
        try:
            # derivative may be an empty str, otherwise should be in derivative database
            if name == '':
                return None
            else:
                formula = self.dfDerivatives[self.dfDerivatives['name'] == name]['formula'].values[0]
        except:
            raise ValueError(
                "No formula provided in 'Derivatives.dat' for derivative '{}'.".format(name))
        if pd.isna(formula):
            raise ValueError("No formula provided in 'Derivatives.dat' for derivative '{}'.".format(name))
        return formula

    def returnLabelStr(self, tupleNames):
        if tupleNames[1]:
            return '-'.join(tupleNames)
        else:
            return tupleNames[0]

    def getDataSerie(self, tupleNames, useformula):
        """Return validated area vectors and errors for one metabolite/derivative.

        Each invalid sample is retained with its original index/area pairs,
        so numerical output can contain blank corrected fractions rather
        than silently dropping the sample or inventing a missing measurement.
        """
        from ..measurements import isotopologue_index, area_vector

        valid, errors = [], []
        length = 2 if useformula else 3
        # Iterate only the samples of the requested ion; get_group retains
        # the source row order, including duplicated and invalid indices.
        for key in self._data_series_keys.get(tupleNames, ()):
            frame = self._groupbyDatafile.get_group(key)
            raw = list(zip(frame.isotopologue, frame.area))
            try:
                pairs = sorted((isotopologue_index(i), v) for i, v in raw)
                if [i for i, _ in pairs] != list(range(len(pairs))):
                    raise ValueError("Missing, duplicated or invalid isotopologue indices; indices must run from 0 without gaps.")
                valid.append([key[length], area_vector([v for _, v in pairs])])
            except ValueError as err:
                errors.append((key[length], str(err), raw))
        return valid, errors
