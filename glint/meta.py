"""Pull per-plate metadata (exposure, plate, solution, phot_calib) for 1949-11-19 .. 1962-12-31.

Metadata only: no source rows. Output data/meta_*.parquet."""
import os

import pandas as pd

import aq

JD0, JD1 = 2433239.5, 2438030.5   # 1949-11-19 .. 1963-01-01
os.makedirs('data', exist_ok=True)

lo, hi = 6000, 97000
step = 1500


def chunked(sql_tpl, name):
    out = f'data/meta_{name}.parquet'
    if os.path.exists(out):
        return pd.read_parquet(out)
    parts = []
    for a in range(lo, hi, step):
        b = a + step - 1
        for attempt in range(3):
            try:
                d = aq.query(sql_tpl.format(a=a, b=b))
                break
            except aq.QueryError as e:
                print(name, a, 'retry', e)
        else:
            raise SystemExit(f'{name} chunk {a} failed')
        parts.append(d)
        print(name, a, len(d), flush=True)
    df = pd.concat(parts, ignore_index=True)
    for c in df.columns:
        if df[c].dtype == object:
            df[c] = df[c].astype(str)
    df.to_parquet(out, index=False)
    return df


exp = chunked(
    "SELECT ex.plate_id, ex.exposure_num, ex.ut_start, ex.ut_mid, ex.ut_end, ex.jd_start, ex.jd_mid, ex.jd_end,"
    " ex.exptime, ex.num_sub, ex.flag_time, ex.ra_icrs, ex.dec_icrs, ex.object_name"
    f" FROM applause_dr4.exposure AS ex WHERE ex.plate_id BETWEEN {{a}} AND {{b}} AND ex.jd_start BETWEEN {JD0} AND {JD1}",
    'exposure')
pl = chunked(
    "SELECT pl.plate_id, pl.archive_id, pl.numexp, pl.observatory, pl.site_longitude, pl.site_latitude, pl.site_elevation,"
    " pl.telescope, pl.ota_name, pl.ota_aperture, pl.ota_foclen, pl.instrument, pl.prism, pl.grating, pl.filter, pl.emulsion,"
    " pl.plate_quality, pl.series, pl.plate_format"
    " FROM applause_dr4.plate AS pl WHERE pl.plate_id BETWEEN {a} AND {b}"
    f" AND pl.plate_id IN (SELECT ex.plate_id FROM applause_dr4.exposure AS ex WHERE ex.jd_start BETWEEN {JD0} AND {JD1})",
    'plate')
so = chunked(
    "SELECT so.plate_id, so.process_id, so.solution_num, so.ra_icrs, so.dec_icrs, so.fov1, so.fov2, so.pixel_scale,"
    " so.source_density, so.num_gaia_edr3, so.stc_polygon"
    " FROM applause_dr4.solution AS so WHERE so.plate_id BETWEEN {a} AND {b}"
    f" AND so.plate_id IN (SELECT ex.plate_id FROM applause_dr4.exposure AS ex WHERE ex.jd_start BETWEEN {JD0} AND {JD1})",
    'solution')
pc = chunked(
    "SELECT pc.plate_id, pc.process_id, pc.solution_num, pc.iteration, pc.plate_mag_lim, pc.faint_limit,"
    " pc.bright_limit, pc.num_calib_stars, pc.rmse_median"
    " FROM applause_dr4.phot_calib AS pc WHERE pc.plate_id BETWEEN {a} AND {b}"
    f" AND pc.plate_id IN (SELECT ex.plate_id FROM applause_dr4.exposure AS ex WHERE ex.jd_start BETWEEN {JD0} AND {JD1})",
    'photcalib')
print({k: len(v) for k, v in dict(exp=exp, pl=pl, so=so, pc=pc).items()})
