"""Raw NEOWISE rows -> per-star visit light curves (PREREG.md 'Light curves'). Writes data/visits.parquet."""
import os, glob
import numpy as np
import pyarrow.parquet as pq
import pyarrow as pa
from astropy.table import Table

HERE = os.path.dirname(os.path.abspath(__file__))
t = Table.read(f'{HERE}/data/gcns_w1.ecsv')
RA0, DE0 = np.array(t['ra']), np.array(t['dec'])
PMRA, PMDE = np.nan_to_num(np.array(t['pmra'])), np.nan_to_num(np.array(t['pmdec']))
EPOCH_MJD = 57388.5  # 2016.0


def process(path):
    r = pq.read_table(path).to_pandas()
    if len(r) == 0:
        return []
    cc = r['cc_flags'].astype(str).str[:2]
    good = ((r['qual_frame'] > 0) & (r['qi_fact'] > 0) & (r['saa_sep'] > 5) &
            (r['moon_masked'].astype(str) == '00') & (cc == '00'))
    r = r[good].copy()
    g = r['gidx'].to_numpy()
    dyr = (r['mjd'].to_numpy() - EPOCH_MJD) / 365.25
    de_p = DE0[g] + PMDE[g] / 3.6e6 * dyr
    ra_p = RA0[g] + PMRA[g] / 3.6e6 * dyr / np.cos(np.radians(DE0[g]))
    sep = np.hypot((r['ra'].to_numpy() - ra_p) * np.cos(np.radians(de_p)), r['dec'].to_numpy() - de_p) * 3600
    r['sep'] = sep
    r = r[r['sep'] <= 2.0]
    # nearest detection per star per exposure
    r = r.sort_values('sep').drop_duplicates(['gidx', 'mjd'])
    pq_ = r['ph_qual'].astype(str)
    out = []
    for gi, s in r.groupby('gidx'):
        s = s.sort_values('mjd')
        m = s['mjd'].to_numpy()
        vis = np.r_[0, np.cumsum(np.diff(m) > 30)]
        q1 = pq_[s.index].str[0].isin(['A', 'B']).to_numpy()
        q2 = pq_[s.index].str[1].isin(['A', 'B']).to_numpy()
        for v in np.unique(vis):
            sel = vis == v
            rec = dict(gidx=int(gi), visit=int(v), mjd=float(m[sel].mean()))
            for band, q in (('w1', q1), ('w2', q2)):
                x = s[f'{band}mpro'].to_numpy()[sel & q]
                x = x[np.isfinite(x)]
                if len(x) >= 5:
                    rec[f'{band}'] = float(np.median(x)); rec[f'{band}_err'] = float(1.253 * np.std(x) / np.sqrt(len(x)))
                    rec[f'{band}_n'] = len(x)
                else:
                    rec[f'{band}'] = np.nan; rec[f'{band}_err'] = np.nan; rec[f'{band}_n'] = len(x)
            out.append(rec)
    return out


if __name__ == '__main__':
    from multiprocessing import Pool
    files = sorted(glob.glob(f'{HERE}/data/raw/chunk_*.parquet'))
    with Pool(8) as p:
        recs = [x for part in p.imap(process, files) for x in part]
    tab = pa.Table.from_pylist(recs)
    pq.write_table(tab, f'{HERE}/data/visits.parquet')
    print(len(files), 'chunks,', len(recs), 'visits,', len({r['gidx'] for r in recs}), 'stars')
