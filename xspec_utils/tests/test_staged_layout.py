"""The xspec_utils readers find an observation's files in its folder staged from the store (laid out as
HEASARC's ObsID folder), and load_data refuses records it cannot match to the epoch before staging."""

from __future__ import annotations

from pathlib import Path

import pytest

from xspec_utils.lib import NICER, NuSTAR, red_ixpe


def _touch(path: Path) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(b"x")
    return str(path)


def _nicer(folder: Path, obs: str, *kinds: str) -> dict:
    """nicerl3-spect's outputs of ``obs`` under their default names in ``folder``, one file per kind."""
    return {k: _touch(folder / NICER.names(obs)[k]) for k in kinds}


def test_nicer_spect_outputs_with_the_scorpeon_model_are_found_where_nicerl3_spect_writes_them(tmp_path):
    obs = "6643010101"
    made = _nicer(tmp_path / "xti/event_cl", obs, "pha", "rmf", "arf", "sky_arf", "bkg_rmf", "bkg_script")
    _touch(tmp_path / "xti/event_cl" / f"ni{obs}_0mpu7_cl.evt")
    assert made["pha"].endswith(f"xti/event_cl/ni{obs}mpu7_sr.pha") and made["bkg_script"].endswith("mpu7_bg.py")
    assert NICER.products(obs, str(tmp_path)) == {
        "folder": str(tmp_path / "xti/event_cl"), "pha": made["pha"], "rmf": made["rmf"], "arf": made["arf"],
        "background": {"script": made["bkg_script"]}}


def test_the_archives_own_products_with_a_static_background_are_found_in_xti_products(tmp_path):
    obs = "6643010101"
    made = _nicer(tmp_path / "xti/products", obs, "pha", "rmf", "arf", "sky_arf", "bkg_file")
    _touch(tmp_path / "xti/event_cl" / f"ni{obs}_0mpu7_cl.evt")   # the cleaned events alone: no spectrum
    assert NICER.products(obs, str(tmp_path)) == {
        "folder": str(tmp_path / "xti/products"), "pha": made["pha"], "rmf": made["rmf"], "arf": made["arf"],
        "background": {"file": made["bkg_file"]}}


@pytest.mark.parametrize("layout, said", [
    ({}, "no spectrum ni6643010101mpu7_sr.pha in"),
    ({"xti/event_cl": ("pha", "rmf", "arf", "bkg_file"), "xti/products": ("pha", "rmf", "arf", "bkg_file")},
     "both"),
    ({"xti/event_cl": ("pha", "arf", "bkg_file")}, "lacks ni6643010101mpu7.rmf"),
    ({"xti/event_cl": ("pha", "rmf", "arf", "bkg_rmf", "bkg_script")}, "lacks ni6643010101mpu7_sk.arf"),
    ({"xti/event_cl": ("pha", "rmf", "arf", "sky_arf", "bkg_rmf", "bkg_script", "bkg_file")},
     "holds both the SCORPEON model"),
    ({"xti/event_cl": ("pha", "rmf", "arf")}, "holds neither of the SCORPEON model"),
])
def test_nicer_products_a_folder_cannot_be_read_as_say_where_and_why(tmp_path, layout, said):
    for sub, kinds in layout.items():
        _nicer(tmp_path / sub, "6643010101", *kinds)
    with pytest.raises(ValueError, match=said):
        NICER.products("6643010101", str(tmp_path))


@pytest.mark.parametrize("key, bucket", [
    ("raw/6643010101/abcd1234/recipe.json", "ixpe"),
    ("raw/6643010101/abcd1234/xti/event_cl/ni6643010101_0mpu7_cl.evt", "nicer")])
def test_nicer_spect_takes_only_a_product_of_the_nicer_bucket(key, bucket):
    record = {"store": "db", "bucket": bucket, "key": key, "version_id": "v"}
    with pytest.raises(ValueError, match="pass the record of a NICER archive download"):
        NICER.observation(record)


def test_nustar_files_are_found_in_the_observation_folder(tmp_path):
    obs = "30702017002"
    products = tmp_path / "products"
    src = [_touch(products / f"nu{obs}{m}01_sr_grp.pha") for m in "AB"]
    bkg = [_touch(products / f"nu{obs}{m}01_bk.pha") for m in "AB"]
    rmf = [_touch(products / f"nu{obs}{m}01_sr.rmf") for m in "AB"]
    assert NuSTAR.pha(obs, str(tmp_path)) == (src, bkg)
    assert NuSTAR.rmf(obs, str(tmp_path)) == rmf


def test_ixpe_level2_files_and_spectra_are_listed_from_the_observation_folder(tmp_path):
    obs = "02008201"
    files = [_touch(tmp_path / "event_l2" / f"ixpe{obs}_det{du}_evt2_v01_rej.fits") for du in (1, 2, 3)]
    assert red_ixpe.get_all_file_list(str(tmp_path), obs) == files
    src = [_touch(tmp_path / "event_l2" / f"ixpe{obs}_det{du}_evt2_v01_rej_src_pha1.fits") for du in (1, 2, 3)]
    bkg = [_touch(tmp_path / "event_l2" / f"ixpe{obs}_det{du}_evt2_v01_rej_bkg_pha1.fits") for du in (1, 2, 3)]
    _touch(tmp_path / "event_l2" / f"ixpe{obs}_det1_evt2_v01_rej_src_pha1q.fits")  # Q/U follow each I file
    assert red_ixpe.spectra(str(tmp_path), obs) == (src, bkg)
    Path(bkg[2]).unlink()
    with pytest.raises(ValueError, match="one bkg PHA1 spectrum of 02008201 DU3"):
        red_ixpe.spectra(str(tmp_path), obs)


def test_ixpe_spectra_of_the_rejected_events_are_read_where_plain_ones_lie_beside_them(tmp_path):
    obs = "03002599"
    rej = [_touch(tmp_path / f"ixpe{obs}_det{du}_evt2_v01_rej_{role}_pha1.fits") for role in ("src", "bkg")
           for du in (1, 2, 3)]
    for role in ("src", "bkg"):
        for du in (1, 2, 3):
            _touch(tmp_path / f"ixpe{obs}_det{du}_evt2_v01_{role}_pha1.fits")
    assert red_ixpe.spectra(str(tmp_path), obs) == (rej[:3], rej[3:])


def test_ixpe_without_level2_events_says_where_it_looked(tmp_path):
    with pytest.raises(ValueError, match="No level-2 event files of 01002901"):
        red_ixpe.get_all_file_list(str(tmp_path), "01002901")


@pytest.mark.parametrize("records, said", [
    ([], "pass one record each"),
    ({"store": "db", "bucket": "ixpe", "key": "pha/01002901/abcd1234/x.fits", "version_id": "v"},
     "pass the record of a product"),
    ({"store": "db", "bucket": "ixpe", "key": "pha/02008201/abcd1234/recipe.json", "version_id": "v"},
     "is a product of"),
    ({"store": "db", "bucket": "ixpe", "key": "pha/01002901/abcd1234/recipe.json"}, "a record is"),
])
def test_load_data_refuses_records_it_cannot_match_to_the_epoch(tmp_path, records, said):
    from xspec_utils.lib import xspec_help

    with pytest.raises(ValueError, match=said):
        xspec_help.load_data({"IXPE": ["01002901"], "STATE": "test"}, ixpe=records, staged=str(tmp_path))


def _background_file(path: Path, **keys: str) -> str:
    """A background spectrum whose SPECTRUM header holds ``keys``."""
    from astropy.io import fits

    spectrum = fits.BinTableHDU.from_columns([fits.Column(name="CHANNEL", format="J", array=[0, 1])],
                                             name="SPECTRUM")
    for key, value in keys.items():
        spectrum.header[key] = value
    fits.HDUList([fits.PrimaryHDU(), spectrum]).writeto(path)
    return str(path)


def test_a_static_background_loads_only_when_scorpeon_made_it(tmp_path):
    scorpeon = _background_file(tmp_path / "scorpeon.pha", FKSRC098="niscorpv22_sky + niscorpv22_swcx",
                                FKSRC099="niscorpv22_nxb + niscorpv22_noise")
    NICER.check_scorpeon_file(scorpeon)
    other = _background_file(tmp_path / "other.pha", HDUCLAS2="BKG")
    with pytest.raises(ValueError, match="is no SCORPEON background spectrum: its header names no FKSRC keyword"):
        NICER.check_scorpeon_file(other)
    fake = _background_file(tmp_path / "fake.pha", FKSRC001="powerlaw")
    with pytest.raises(ValueError, match="FKSRC001='powerlaw'"):
        NICER.check_scorpeon_file(fake)


@pytest.mark.parametrize("erange", [[0.1, 10.0], [1.0, 16.0], [5.0, 2.0]])
def test_load_data_refuses_a_nicer_range_beyond_the_channels_nicerl3_spect_marks_good(tmp_path, erange):
    from xspec_utils.lib import xspec_help

    record = {"store": "db", "bucket": "nicer", "key": "spect/6643010101/abcd1234/recipe.json", "version_id": "v"}
    with pytest.raises(ValueError, match="nicer_erange: notice a range within 0.22-15.01 keV"):
        xspec_help.load_data({"NICER": ["6643010101"], "STATE": "test"}, nicer=[record], nicer_erange=erange,
                             staged=str(tmp_path))
    assert not any(tmp_path.iterdir()), "refused before staging"
