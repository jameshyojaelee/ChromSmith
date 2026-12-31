#!/usr/bin/env python3
"""Reproducible fetcher for ChromSmith Phase 1+ real public chromatography V&V corpus.

Downloads strictly permissive (CC0 1.0, CC-BY-4.0, MIT, BSD-2/3-Clause, Apache-2.0)
real public datasets across all supported ChromSmith input families into an out-of-repo
cache directory (default: $CHROMSMITH_VV_DIR/cache or a temp directory outside the repo) and updates
scripts/vv/datasets_manifest.json with verified sizes and SHA-256 hashes.
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import os
import pathlib
import sys
import tempfile
import zipfile
from typing import Any

import requests

ALLOWED_LICENSES = {
    "CC0-1.0",
    "Public Domain",
    "CC-BY-4.0",
    "MIT",
    "BSD-2-Clause",
    "BSD-3-Clause",
    "Apache-2.0",
}

ALLOWED_PROVENANCE_KINDS = {
    "instrument",
    "open_synthetic_fixture",
    "edge_negative",
}

OPEN_SYNTHETIC_FIXTURE_IDS = {
    "fplc_zip_02_empty_curve",
    "fplc_zip_03_multi_chrom",
    "fplc_zip_04_multi_sample",
    "fplc_zip_05_single_uv",
    "csv_mit_sec_sample",
    "csv_mit_hplc_inj01",
}


def resolve_provenance_kind(spec: dict[str, Any]) -> str:
    kind = spec.get("provenance_kind")
    if kind is None:
        if spec["family"] == "edge_negative":
            kind = "edge_negative"
        elif spec["id"] in OPEN_SYNTHETIC_FIXTURE_IDS:
            kind = "open_synthetic_fixture"
        else:
            kind = "instrument"
    if kind not in ALLOWED_PROVENANCE_KINDS:
        raise ValueError(f"Invalid provenance_kind {kind!r} on {spec['id']}")
    return kind


DATASET_SPECS: list[dict[str, Any]] = [
    # -------------------------------------------------------------------------
    # Family A: Real .mzML files (18 files)
    # -------------------------------------------------------------------------
    {
        "id": "mzml_pwiz_tiny_1_1",
        "family": "mzml",
        "rel_path": "mzml/pwiz_tiny_1_1.mzML",
        "url": "https://raw.githubusercontent.com/ProteoWizard/pwiz/master/example_data/tiny.pwiz.1.1.mzML",
        "license": "Apache-2.0",
        "source": "ProteoWizard/pwiz",
        "notes": "Official HUPO-PSI mzML 1.1.0 reference with MS1/MS2 spectra and TIC/SIC chromatograms",
    },
    {
        "id": "mzml_pwiz_small_1_1",
        "family": "mzml",
        "rel_path": "mzml/pwiz_small_1_1.mzML",
        "url": "https://raw.githubusercontent.com/ProteoWizard/pwiz/master/example_data/small.pwiz.1.1.mzML",
        "license": "Apache-2.0",
        "source": "ProteoWizard/pwiz",
        "notes": "Real FT/IT LC-MS run with TIC chromatogram and MS1/MS2 spectra (~5.1 MB)",
    },
    {
        "id": "mzml_pwiz_zstd",
        "family": "mzml",
        "rel_path": "mzml/pwiz_zstd_io.mzML",
        "url": "https://raw.githubusercontent.com/ProteoWizard/pwiz/master/pwiz/data/msdata/test/TestData/mzml/zstdIOTest.mzML",
        "license": "Apache-2.0",
        "source": "ProteoWizard/pwiz",
        "notes": "Zstandard-compressed mzML codec edge case (MS:1003780)",
    },
    {
        "id": "mzml_openms_uv_vis_pda",
        "family": "mzml",
        "rel_path": "mzml/openms_uv_vis_pda.mzML",
        "url": "https://raw.githubusercontent.com/OpenMS/OpenMS/develop/src/tests/class_tests/openms/data/20171013_HMP_C61_ISO_P1_GA1_UV_VIS_2.mzML",
        "license": "BSD-3-Clause",
        "source": "OpenMS/OpenMS",
        "notes": "Real 3D UV-VIS / PDA absorption spectrum mzML",
    },
    {
        "id": "mzml_openms_mrm_srm",
        "family": "mzml",
        "rel_path": "mzml/openms_mrm_srm.mzML",
        "url": "https://raw.githubusercontent.com/OpenMS/OpenMS/develop/src/tests/class_tests/openms/data/FeatureFinderAlgorithmMRM_input.mzML",
        "license": "BSD-3-Clause",
        "source": "OpenMS/OpenMS",
        "notes": "Real MRM/SRM multi-transition chromatogram mzML",
    },
    {
        "id": "mzml_openms_chrom_only",
        "family": "mzml",
        "rel_path": "mzml/openms_chrom_only.chrom.mzML",
        "url": "https://raw.githubusercontent.com/OpenMS/OpenMS/develop/src/tests/class_tests/openms/data/MSChromatogramParquetConsumer_1_output.chrom.mzML",
        "license": "BSD-3-Clause",
        "source": "OpenMS/OpenMS",
        "notes": "Chromatogram-only SRM/MRM mzML",
    },
    {
        "id": "mzml_openms_indexed_1",
        "family": "mzml",
        "rel_path": "mzml/openms_indexed_1.mzML",
        "url": "https://raw.githubusercontent.com/OpenMS/OpenMS/develop/src/tests/class_tests/openms/data/IndexedmzMLFile_1.mzML",
        "license": "BSD-3-Clause",
        "source": "OpenMS/OpenMS",
        "notes": "Real <indexedmzML> with spectra and chromatograms",
    },
    {
        "id": "mzml_openms_4_indexed",
        "family": "mzml",
        "rel_path": "mzml/openms_mzml_4_indexed.mzML",
        "url": "https://raw.githubusercontent.com/OpenMS/OpenMS/develop/src/tests/class_tests/openms/data/MzMLFile_4_indexed.mzML",
        "license": "BSD-3-Clause",
        "source": "OpenMS/OpenMS",
        "notes": "Indexed mzML reference fixture",
    },
    {
        "id": "mzml_openms_6_compressed",
        "family": "mzml",
        "rel_path": "mzml/openms_mzml_6_compressed.mzML",
        "url": "https://raw.githubusercontent.com/OpenMS/OpenMS/develop/src/tests/class_tests/openms/data/MzMLFile_6_compressed.mzML",
        "license": "BSD-3-Clause",
        "source": "OpenMS/OpenMS",
        "notes": "Zlib-compressed mzML fixture",
    },
    {
        "id": "mzml_openms_6_uncompressed",
        "family": "mzml",
        "rel_path": "mzml/openms_mzml_6_uncompressed.mzML",
        "url": "https://raw.githubusercontent.com/OpenMS/OpenMS/develop/src/tests/class_tests/openms/data/MzMLFile_6_uncompressed.mzML",
        "license": "BSD-3-Clause",
        "source": "OpenMS/OpenMS",
        "notes": "Uncompressed mzML paired with compressed fixture",
    },
    {
        "id": "mzml_openms_elution_peak",
        "family": "mzml",
        "rel_path": "mzml/openms_elution_peak.mzML",
        "url": "https://raw.githubusercontent.com/OpenMS/OpenMS/develop/src/tests/class_tests/openms/data/ElutionPeakDetection_input1.mzML",
        "license": "BSD-3-Clause",
        "source": "OpenMS/OpenMS",
        "notes": "Real LC-MS elution profiles",
    },
    {
        "id": "mzml_openms_indexed_2_broken",
        "family": "mzml",
        "rel_path": "mzml/openms_indexed_2_broken.mzML",
        "url": "https://raw.githubusercontent.com/OpenMS/OpenMS/develop/src/tests/class_tests/openms/data/IndexedmzMLFile_2_broken.mzML",
        "license": "BSD-3-Clause",
        "source": "OpenMS/OpenMS",
        "notes": "Real broken-offset <indexedmzML> recovery edge case",
    },
    {
        "id": "mzml_pymzml_mini_chrom",
        "family": "mzml",
        "rel_path": "mzml/pymzml_mini_chrom.mzML",
        "url": "https://raw.githubusercontent.com/pymzml/pymzML/dev/tests/data/mini.chrom.mzML",
        "license": "MIT",
        "source": "pymzml/pymzML",
        "notes": "Real chromatogram-only SRM mzML",
    },
    {
        "id": "mzml_pymzml_mini_numpress_chrom",
        "family": "mzml",
        "rel_path": "mzml/pymzml_mini_numpress_chrom.mzML",
        "url": "https://raw.githubusercontent.com/pymzml/pymzML/dev/tests/data/mini_numpress.chrom.mzML",
        "license": "MIT",
        "source": "pymzml/pymzML",
        "notes": "Real MS-Numpress compressed chromatogram mzML",
    },
    {
        "id": "mzml_pymzml_example",
        "family": "mzml",
        "rel_path": "mzml/pymzml_example.mzML",
        "url": "https://raw.githubusercontent.com/pymzml/pymzML/dev/tests/data/example.mzML",
        "license": "MIT",
        "source": "pymzml/pymzML",
        "notes": "Real MS1/MS2 LC-MS mzML",
    },
    {
        "id": "mzml_pyteomics_test",
        "family": "mzml",
        "rel_path": "mzml/pyteomics_test.mzML",
        "url": "https://raw.githubusercontent.com/levitsky/pyteomics/master/tests/test.mzML",
        "license": "Apache-2.0",
        "source": "levitsky/pyteomics",
        "notes": "Real referenceableParamGroup mzML test file",
    },
    {
        "id": "mzml_mzdata_small",
        "family": "mzml",
        "rel_path": "mzml/mzdata_small.mzML",
        "url": "https://raw.githubusercontent.com/mobiusklein/mzdata/main/test/data/small.mzML",
        "license": "Apache-2.0",
        "source": "mobiusklein/mzdata",
        "notes": "Real indexed LC-MS mzML",
    },
    {
        "id": "mzml_zenodo_microalgae_lcms",
        "family": "mzml",
        "rel_path": "mzml/zenodo_microalgae_pos_L4.mzML",
        "url": "https://zenodo.org/api/records/10143233/files/KSS_210401_ENDOpos_L4.mzML/content",
        "license": "CC-BY-4.0",
        "source": "Zenodo:10143233",
        "notes": "Full-scale real untargeted LC-MS/MS run from microalgal co-culture (~32 MB)",
    },
    # -------------------------------------------------------------------------
    # Family B: Real ANDI-Chrom & ANDI-MS NetCDF-3 .cdf files (10 unique files)
    # -------------------------------------------------------------------------
    {
        "id": "cdf_cheminfo_agilent_hplc",
        "family": "andi_cdf",
        "rel_path": "cdf/cheminfo_agilent_hplc.cdf",
        "url": "https://raw.githubusercontent.com/cheminfo/netcdf-gcms/main/src/__tests__/data/agilent-hplc.cdf",
        "license": "MIT",
        "source": "cheminfo/netcdf-gcms",
        "notes": "Real Agilent HPLC ANDI-Chrom NetCDF-3 file",
    },
    {
        "id": "cdf_cheminfo_agilent_hplc2",
        "family": "andi_cdf",
        "rel_path": "cdf/cheminfo_agilent_hplc2.cdf",
        "url": "https://raw.githubusercontent.com/cheminfo/netcdf-gcms/main/src/__tests__/data/agilent-hplc2.cdf",
        "license": "MIT",
        "source": "cheminfo/netcdf-gcms",
        "notes": "Real Agilent HPLC ANDI-Chrom NetCDF-3 file #2",
    },
    {
        "id": "cdf_cheminfo_agilent_gcms_tic",
        "family": "andi_cdf",
        "rel_path": "cdf/cheminfo_agilent_gcms_tic.cdf",
        "url": "https://raw.githubusercontent.com/cheminfo/netcdf-gcms/main/src/__tests__/data/agilent-gcms-tic.cdf",
        "license": "MIT",
        "source": "cheminfo/netcdf-gcms",
        "notes": "Real Agilent GC-MS TIC ANDI NetCDF-3 file",
    },
    {
        "id": "cdf_cheminfo_agilent_gcms",
        "family": "andi_cdf",
        "rel_path": "cdf/cheminfo_agilent_gcms.cdf",
        "url": "https://raw.githubusercontent.com/cheminfo/netcdf-gcms/main/src/__tests__/data/agilent-gcms.cdf",
        "license": "MIT",
        "source": "cheminfo/netcdf-gcms",
        "notes": "Real Agilent GC-MS ANDI-MS NetCDF-3 file",
    },
    {
        "id": "cdf_cheminfo_advion_gcms",
        "family": "andi_cdf",
        "rel_path": "cdf/cheminfo_advion_gcms.cdf",
        "url": "https://raw.githubusercontent.com/cheminfo/netcdf-gcms/main/src/__tests__/data/advion-gcms.cdf",
        "license": "MIT",
        "source": "cheminfo/netcdf-gcms",
        "notes": "Real Advion GC-MS ANDI-MS NetCDF-3 file",
    },
    {
        "id": "cdf_cheminfo_bruker_gcms",
        "family": "andi_cdf",
        "rel_path": "cdf/cheminfo_bruker_gcms.cdf",
        "url": "https://raw.githubusercontent.com/cheminfo/netcdf-gcms/main/src/__tests__/data/bruker-gcms.cdf",
        "license": "MIT",
        "source": "cheminfo/netcdf-gcms",
        "notes": "Real Bruker GC-MS ANDI-MS NetCDF-3 file",
    },
    {
        "id": "cdf_cheminfo_finnigan_gcms",
        "family": "andi_cdf",
        "rel_path": "cdf/cheminfo_finnigan_gcms.cdf",
        "url": "https://raw.githubusercontent.com/cheminfo/netcdf-gcms/main/src/__tests__/data/finnigan-gcms.cdf",
        "license": "MIT",
        "source": "cheminfo/netcdf-gcms",
        "notes": "Real Finnigan GC-MS ANDI-MS NetCDF-3 file",
    },
    {
        "id": "cdf_cheminfo_shimadzu_gcms",
        "family": "andi_cdf",
        "rel_path": "cdf/cheminfo_shimadzu_gcms.cdf",
        "url": "https://raw.githubusercontent.com/cheminfo/netcdf-gcms/main/src/__tests__/data/shimadzu-gcms.cdf",
        "license": "MIT",
        "source": "cheminfo/netcdf-gcms",
        "notes": "Real Shimadzu GC-MS ANDI-MS NetCDF-3 file",
    },
    {
        "id": "cdf_zenodo_2dlc_std",
        "family": "andi_cdf",
        "rel_path": "cdf/zenodo_2dlc_S20PPM01.CDF",
        "url": "https://zenodo.org/api/records/18254686/files/S20PPM01.CDF/content",
        "license": "CC-BY-4.0",
        "source": "Zenodo:18254686",
        "notes": "Real 2D-LC analytical standard CDF (~11.8 MB)",
    },
    {
        "id": "cdf_zenodo_gcms_dairy",
        "family": "andi_cdf",
        "rel_path": "cdf/zenodo_gcms_SLA_5.cdf",
        "url": "https://zenodo.org/api/records/7729413/files/SLA_5.cdf/content",
        "license": "CC0-1.0",
        "source": "Zenodo:7729413",
        "notes": "Real CC0 GC-MS lipid analysis CDF (~8.7 MB)",
    },
    # -------------------------------------------------------------------------
    # Family C: Real Allotrope ASM .json files (5 files, MIT)
    # -------------------------------------------------------------------------
    {
        "id": "asm_openlab_luxo_hplc",
        "family": "allotrope_asm",
        "rel_path": "asm/openlab_luxo_hplc.json",
        "url": "https://raw.githubusercontent.com/Benchling-Open-Source/allotropy/main/tests/parsers/agilent_openlab_cds/testdata/Luxo%20HPLC-2023-09-01%2007-52-44-04-00.json",
        "license": "MIT",
        "source": "Benchling-Open-Source/allotropy",
        "notes": "Real multi-injection HPLC Allotrope ASM JSON with chromatogram data cubes",
    },
    {
        "id": "asm_openlab_sirius",
        "family": "allotrope_asm",
        "rel_path": "asm/openlab_sirius.json",
        "url": "https://raw.githubusercontent.com/Benchling-Open-Source/allotropy/main/tests/parsers/agilent_openlab_cds/testdata/Sirius-2023-09-01%2007-52-44-04-00.json",
        "license": "MIT",
        "source": "Benchling-Open-Source/allotropy",
        "notes": "Real LC Allotrope ASM JSON",
    },
    {
        "id": "asm_openlab_sirius_control",
        "family": "allotrope_asm",
        "rel_path": "asm/openlab_sirius_control.json",
        "url": "https://raw.githubusercontent.com/Benchling-Open-Source/allotropy/main/tests/parsers/agilent_openlab_cds/testdata/Sirius-control-2023-09-01%2007-52-44-04-00.json",
        "license": "MIT",
        "source": "Benchling-Open-Source/allotropy",
        "notes": "Real LC control Allotrope ASM JSON",
    },
    {
        "id": "asm_openlab_sirius_gpc",
        "family": "allotrope_asm",
        "rel_path": "asm/openlab_sirius_gpc.json",
        "url": "https://raw.githubusercontent.com/Benchling-Open-Source/allotropy/main/tests/parsers/agilent_openlab_cds/testdata/Sirius-gpc-2023-09-01%2007-52-44-04-00.json",
        "license": "MIT",
        "source": "Benchling-Open-Source/allotropy",
        "notes": "Real GPC/SEC Allotrope ASM JSON",
    },
    {
        "id": "asm_openlab_sirius_single_inj",
        "family": "allotrope_asm",
        "rel_path": "asm/openlab_sirius_single_inj.json",
        "url": "https://raw.githubusercontent.com/Benchling-Open-Source/allotropy/main/tests/parsers/agilent_openlab_cds/testdata/Sirius-single-injection-2023-09-01%2007-52-44-04-00.json",
        "license": "MIT",
        "source": "Benchling-Open-Source/allotropy",
        "notes": "Real single-injection LC Allotrope ASM JSON with multiple measurement documents",
    },
    # -------------------------------------------------------------------------
    # Family D: Real Protein Purification FPLC .zip archives (5 files, MIT, content-addressed blobs)
    # -------------------------------------------------------------------------
    {
        "id": "fplc_zip_01_full_run",
        "family": "fplc_zip",
        "rel_path": "fplc_zip/fplc_purif_01.zip",
        "url": "https://api.github.com/repos/Benchling-Open-Source/allotropy/git/blobs/808dff9a113925f17cac8dba320cadb70f28cfeb",
        "headers": {"Accept": "application/vnd.github.raw"},
        "license": "MIT",
        "source": "Benchling-Open-Source/allotropy (git blob)",
        "notes": "Real multi-channel FPLC purification ZIP archive with Chrom.1.Xml and nested binary curve ZIPs",
    },
    {
        "id": "fplc_zip_02_empty_curve",
        "family": "fplc_zip",
        "rel_path": "fplc_zip/fplc_purif_02_empty_curve.zip",
        "url": "https://api.github.com/repos/Benchling-Open-Source/allotropy/git/blobs/e50d2eee00993f090888b0dd890d55110ce7057a",
        "headers": {"Accept": "application/vnd.github.raw"},
        "license": "MIT",
        "source": "Benchling-Open-Source/allotropy (git blob)",
        "notes": "Real FPLC purification ZIP archive edge case with empty curve stream",
    },
    {
        "id": "fplc_zip_03_multi_chrom",
        "family": "fplc_zip",
        "rel_path": "fplc_zip/fplc_purif_03_multi_chrom.zip",
        "url": "https://api.github.com/repos/Benchling-Open-Source/allotropy/git/blobs/560c1f049daa8023250885a55c0cabff1d33bb22",
        "headers": {"Accept": "application/vnd.github.raw"},
        "license": "MIT",
        "source": "Benchling-Open-Source/allotropy (git blob)",
        "notes": "Real FPLC purification ZIP archive containing multiple chromatograms",
    },
    {
        "id": "fplc_zip_04_multi_sample",
        "family": "fplc_zip",
        "rel_path": "fplc_zip/fplc_purif_04_multi_sample.zip",
        "url": "https://api.github.com/repos/Benchling-Open-Source/allotropy/git/blobs/87698ad8c2114279cfbbd83495ab8a2f559dd5e6",
        "headers": {"Accept": "application/vnd.github.raw"},
        "license": "MIT",
        "source": "Benchling-Open-Source/allotropy (git blob)",
        "notes": "Real FPLC purification ZIP archive with multiple sample IDs",
    },
    {
        "id": "fplc_zip_05_single_uv",
        "family": "fplc_zip",
        "rel_path": "fplc_zip/fplc_purif_05_single_uv.zip",
        "url": "https://api.github.com/repos/Benchling-Open-Source/allotropy/git/blobs/5269342225c89aa5a3e0f08b4bcbac6379f7d4e0",
        "headers": {"Accept": "application/vnd.github.raw"},
        "license": "MIT",
        "source": "Benchling-Open-Source/allotropy (git blob)",
        "notes": "Real FPLC purification ZIP archive with single UV curve",
    },
    # -------------------------------------------------------------------------
    # Family E: Real Public HPLC / SEC / FPLC Tabular CSV & TSV Datasets (11 files)
    # -------------------------------------------------------------------------
    {
        "id": "csv_zenodo_hplc_microalgae_whole",
        "family": "tabular_csv",
        "rel_path": "tabular/zenodo_hplc_microalgae_whole.csv",
        "url": "https://zenodo.org/api/records/10941441/files/S4%20Whole%20cell.csv/content",
        "license": "CC-BY-4.0",
        "source": "Zenodo:10941441",
        "notes": "Real microalgal HPLC chromatogram (semicolon delimiter + European decimal comma)",
    },
    {
        "id": "csv_zenodo_hplc_microalgae_broken",
        "family": "tabular_csv",
        "rel_path": "tabular/zenodo_hplc_microalgae_broken.csv",
        "url": "https://zenodo.org/api/records/10941441/files/S4%20Broken%20cell.csv/content",
        "license": "CC-BY-4.0",
        "source": "Zenodo:10941441",
        "notes": "Real microalgal HPLC chromatogram #2 (semicolon delimiter + European decimal comma)",
    },
    {
        "id": "csv_zenodo_sec_silicone_s35",
        "family": "tabular_csv",
        "rel_path": "tabular/zenodo_sec_silicone_figS35.csv",
        "url": "https://zenodo.org/api/records/10511437/files/Figure_S35.csv/content",
        "license": "CC0-1.0",
        "source": "Zenodo:10511437",
        "notes": "Real CC0 SEC chromatogram trace (headerless 2-column CSV)",
    },
    {
        "id": "csv_zenodo_sec_silicone_s31",
        "family": "tabular_csv",
        "rel_path": "tabular/zenodo_sec_silicone_figS31.csv",
        "url": "https://zenodo.org/api/records/10511437/files/Figure_S31.csv/content",
        "license": "CC0-1.0",
        "source": "Zenodo:10511437",
        "notes": "Real CC0 SEC chromatogram trace #2 (headerless 2-column CSV)",
    },
    {
        "id": "csv_zenodo_sec_ppr_a280_a260",
        "family": "tabular_csv",
        "rel_path": "tabular/zenodo_sec_ppr_a280_a260.csv",
        "url": "https://zenodo.org/api/records/11323228/files/Figure_S4A.zip/content",
        "zip_member": "Figure_S4A/Chromatogram/Figure_S4A_chromatogram.csv",
        "license": "CC-BY-4.0",
        "source": "Zenodo:11323228",
        "notes": "Real protein-RNA SEC chromatogram with time, volume, categorical label, a280, and a260",
    },
    {
        "id": "csv_zenodo_fplc_sec_fossp17_binder1",
        "family": "tabular_csv",
        "rel_path": "tabular/zenodo_fplc_sec_fossp17_binder1.csv",
        "url": "https://zenodo.org/api/records/24141892/files/04_biophysics.zip/content",
        "zip_member": "04_biophysics/analytical_SEC/Analytical SEC raw data_Fig4A+FigS6A/1st batch FoSSP17+Fobinder1.csv",
        "license": "CC-BY-4.0",
        "source": "Zenodo:24141892",
        "notes": "Real FPLC/SEC UTF-16LE multi-channel ragged XY export (UV 1_280, Cond, Conc B, Injection, Run Log, Fraction)",
    },
    {
        "id": "csv_zenodo_fplc_sec_fossp17_alone",
        "family": "tabular_csv",
        "rel_path": "tabular/zenodo_fplc_sec_fossp17_alone.csv",
        "url": "https://zenodo.org/api/records/24141892/files/04_biophysics.zip/content",
        "zip_member": "04_biophysics/analytical_SEC/Analytical SEC raw data_Fig4A+FigS6A/3rd batch FoSSP17.csv",
        "license": "CC-BY-4.0",
        "source": "Zenodo:24141892",
        "notes": "Real FPLC/SEC UTF-16LE multi-channel export (monomer reference)",
    },
    {
        "id": "csv_zenodo_hplc_dad_210nm",
        "family": "tabular_csv",
        "rel_path": "tabular/zenodo_hplc_dad_210nm.csv",
        "url": "https://zenodo.org/api/records/14741873/files/Source%20data%20HPLC,%20ESI-MS,%20UV-VIS.zip/content",
        "zip_member": "Source data HPLC, ESI-MS, UV-VIS/Figure 5/HPLC  min.csv",
        "license": "CC-BY-4.0",
        "source": "Zenodo:14741873",
        "notes": "Real DAD HPLC UV 210 nm chromatogram with '#'-prefixed header lines",
    },
    {
        "id": "csv_zenodo_hplc_dad_278nm",
        "family": "tabular_csv",
        "rel_path": "tabular/zenodo_hplc_dad_278nm.csv",
        "url": "https://zenodo.org/api/records/14741873/files/Source%20data%20HPLC,%20ESI-MS,%20UV-VIS.zip/content",
        "zip_member": "Source data HPLC, ESI-MS, UV-VIS/Figure 5/HPLC 278  min.csv",
        "license": "CC-BY-4.0",
        "source": "Zenodo:14741873",
        "notes": "Real DAD HPLC UV 278 nm chromatogram with '#'-prefixed header lines",
    },
    {
        "id": "csv_mit_sec_sample",
        "family": "tabular_csv",
        "rel_path": "tabular/mit_sec_sample_run.csv",
        "url": "https://raw.githubusercontent.com/rayliulhr/sec-chromatogram-tools/main/data/synthetic_sample_run.csv",
        "license": "MIT",
        "source": "rayliulhr/sec-chromatogram-tools",
        "notes": "MIT SEC benchmark chromatogram CSV",
    },
    {
        "id": "csv_mit_hplc_inj01",
        "family": "tabular_csv",
        "rel_path": "tabular/mit_hplc_inj01.csv",
        "url": "https://raw.githubusercontent.com/rayliulhr/hplc-peak-integration/main/data/synthetic/sample_inj01.csv",
        "license": "MIT",
        "source": "rayliulhr/hplc-peak-integration",
        "notes": "MIT HPLC multi-peak benchmark chromatogram CSV",
    },
    # -------------------------------------------------------------------------
    # Family F: Real-World Edge & Negative Test Files (5 files)
    # -------------------------------------------------------------------------
    {
        "id": "edge_non_chrom_netcdf_madis",
        "family": "edge_negative",
        "expected_parser": "andi_cdf",
        "rel_path": "edge/non_chrom_madis_sao.cdf",
        "url": "https://raw.githubusercontent.com/cheminfo/netcdf-gcms/main/src/__tests__/data/madis-sao.nc",
        "license": "MIT",
        "source": "cheminfo/netcdf-gcms",
        "notes": "Valid non-chromatography NetCDF-3 file (meteorological data); must reject cleanly without panic",
    },
    {
        "id": "edge_non_chrom_netcdf_ichthyop",
        "family": "edge_negative",
        "expected_parser": "andi_cdf",
        "rel_path": "edge/non_chrom_ichthyop.cdf",
        "url": "https://raw.githubusercontent.com/cheminfo/netcdfjs/main/src/__tests__/data/ichthyop.nc",
        "license": "MIT",
        "source": "cheminfo/netcdfjs",
        "notes": "Valid non-chromatography NetCDF-3 file; must reject cleanly without panic",
    },
    {
        "id": "edge_non_chrom_zip_absq",
        "family": "edge_negative",
        "expected_parser": "fplc_zip",
        "rel_path": "edge/non_chrom_absq.zip",
        "url": "https://raw.githubusercontent.com/Benchling-Open-Source/allotropy/main/tests/parsers/appbio_absolute_q/testdata/Appbio_AbsoluteQ_zip_test.zip",
        "license": "MIT",
        "source": "Benchling-Open-Source/allotropy",
        "notes": "Valid non-FPLC ZIP archive (no Chrom.1.Xml); must reject cleanly",
    },
    {
        "id": "edge_non_chrom_asm_plate",
        "family": "edge_negative",
        "expected_parser": "allotrope_asm",
        "rel_path": "edge/non_chrom_asm_plate.json",
        "url": "https://raw.githubusercontent.com/Benchling-Open-Source/allotropy/main/tests/parsers/agilent_gen5/testdata/fluorescence/endpoint_singleplate_monochromator_withoutStepLabel.json",
        "license": "MIT",
        "source": "Benchling-Open-Source/allotropy",
        "notes": "Valid plate-reader Allotrope ASM JSON (not liquid chromatography); must reject cleanly",
    },
    {
        "id": "edge_real_ole2_cfb",
        "family": "edge_negative",
        "expected_parser": "legacy_res",
        "rel_path": "edge/real_ole2_non_fplc.res",
        "url": "https://raw.githubusercontent.com/decalage2/olefile/master/tests/images/test-ole-file.doc",
        "license": "BSD-2-Clause",
        "source": "decalage2/olefile",
        "notes": "Real OLE2/CFB v3 container without FPLC curves; verifies read_cfb_streams on authentic OLE2 and clean rejection by LegacyResCompound::parse_bytes",
    },
]


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    default_vv_root = pathlib.Path(
        os.environ.get(
            "CHROMSMITH_VV_DIR",
            str(pathlib.Path(tempfile.gettempdir()) / "chromsmith-vv"),
        )
    )
    parser.add_argument(
        "--cache-dir",
        type=pathlib.Path,
        default=default_vv_root / "cache",
        help="Directory outside the git repo to store downloaded raw datasets.",
    )
    parser.add_argument(
        "--manifest",
        type=pathlib.Path,
        default=pathlib.Path(__file__).resolve().parent / "datasets_manifest.json",
        help="Path to write verified datasets manifest JSON.",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Re-download files even if already present in cache.",
    )
    args = parser.parse_args()

    cache_dir: pathlib.Path = args.cache_dir
    cache_dir.mkdir(parents=True, exist_ok=True)

    session = requests.Session()
    session.headers["User-Agent"] = "ChromSmith-VV-Fetcher/1.0"

    # Cache downloaded outer ZIP archives in memory during one run so multi-member
    # Zenodo ZIP extractions only download once.
    outer_zip_cache: dict[str, bytes] = {}

    manifest_entries: list[dict[str, Any]] = []
    failures: list[str] = []

    for spec in DATASET_SPECS:
        lic = spec["license"]
        if lic not in ALLOWED_LICENSES:
            raise ValueError(f"Disallowed license {lic!r} on {spec['id']}")

        dest = cache_dir / spec["rel_path"]
        dest.parent.mkdir(parents=True, exist_ok=True)

        if dest.exists() and not args.force:
            raw = dest.read_bytes()
            status = "cached"
        else:
            url = spec["url"]
            headers = spec.get("headers") or {}
            zip_member = spec.get("zip_member")
            try:
                if zip_member:
                    if url not in outer_zip_cache:
                        resp = session.get(url, headers=headers, timeout=120)
                        resp.raise_for_status()
                        outer_zip_cache[url] = resp.content
                    with zipfile.ZipFile(io.BytesIO(outer_zip_cache[url])) as zf:
                        raw = zf.read(zip_member)
                else:
                    resp = session.get(url, headers=headers, timeout=120)
                    resp.raise_for_status()
                    raw = resp.content
                dest.write_bytes(raw)
                status = "downloaded"
            except Exception as exc:
                failures.append(f"{spec['id']}: {exc}")
                print(f"[FAIL] {spec['id']}: {exc}", file=sys.stderr)
                continue

        digest = sha256_bytes(raw)
        provenance_kind = resolve_provenance_kind(spec)
        entry = {
            "id": spec["id"],
            "family": spec["family"],
            "provenance_kind": provenance_kind,
            "rel_path": spec["rel_path"],
            "url": spec["url"],
            "license": lic,
            "source": spec["source"],
            "size_bytes": len(raw),
            "sha256": digest,
            "notes": spec["notes"],
        }
        if "zip_member" in spec:
            entry["zip_member"] = spec["zip_member"]
        if "expected_parser" in spec:
            entry["expected_parser"] = spec["expected_parser"]
        manifest_entries.append(entry)
        print(f"[{status.upper():10s}] {spec['id']:35s} {len(raw):>10d} B  {digest[:12]}  ({lic})")

    manifest_doc = {
        "schema_version": 1,
        "license_policy": sorted(ALLOWED_LICENSES),
        "dataset_count": len(manifest_entries),
        "total_bytes": sum(e["size_bytes"] for e in manifest_entries),
        "datasets": manifest_entries,
    }
    args.manifest.parent.mkdir(parents=True, exist_ok=True)
    args.manifest.write_text(json.dumps(manifest_doc, indent=2) + "\n", encoding="utf-8")
    print(
        f"\nManifest written to {args.manifest} "
        f"({len(manifest_entries)}/{len(DATASET_SPECS)} datasets, "
        f"{manifest_doc['total_bytes'] / (1024 * 1024):.2f} MiB total)"
    )

    if failures:
        print(f"Encountered {len(failures)} failures:", file=sys.stderr)
        for f in failures:
            print(f"  - {f}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
