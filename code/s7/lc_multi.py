"""Bulk NEOWISE per-visit medians for many stars via Gator multi-position upload.
Usage: lc_multi.py input.csv(name,ra,dec) out.csv [chunk] [workers]"""
import sys, os, time
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np, pandas as pd
from gator_multi import multi, parse


def epochs(d):
    cc = d.cc_flags.astype(str).str.zfill(4)
    d = d[(d.qual_frame > 0) & (d.saa_sep > 0) & cc.str[:2].eq('00')].sort_values('mjd')
    out = []
    if not len(d):
        return out
    for _, g in d.groupby((d.mjd.diff() > 30).cumsum()):
        row = {'mjd': g.mjd.median(), 'n': len(g),
               'dra': float(((g.ra - g.ra_01) * np.cos(np.radians(g.dec_01))).median() * 3600),
               'ddec': float((g.dec - g.dec_01).median() * 3600)}
        for b in ('w1', 'w2'):
            v = g[[f'{b}mpro', f'{b}sigmpro']].dropna()
            if len(v) >= 4:
                med = v[f'{b}mpro'].median()
                mad = 1.4826 * (v[f'{b}mpro'] - med).abs().median()
                row[b] = med
                row[f'e{b}'] = 1.25 * max(mad, v[f'{b}sigmpro'].median()) / np.sqrt(len(v))
                row[f's{b}'] = mad
                row[f'n{b}'] = len(v)
        out.append(row)
    return out


FIELDS = ['mjd', 'n', 'dra', 'ddec', 'w1', 'ew1', 'sw1', 'nw1', 'w2', 'ew2', 'sw2', 'nw2']


def chunk_job(c):
    err = None
    for attempt in range(3):
        try:
            d = parse(multi(c, timeout=1800))
            return c, d, None
        except Exception as e:
            err = str(e)[:300]
    return c, None, err


if __name__ == '__main__':
    inp, outp = sys.argv[1], sys.argv[2]
    size = int(sys.argv[3]) if len(sys.argv) > 3 else 100
    W = int(sys.argv[4]) if len(sys.argv) > 4 else 4
    s = pd.read_csv(inp)
    done = set(pd.read_csv(outp).name.astype(str)) if os.path.exists(outp) and os.path.getsize(outp) else set()
    s = s[~s.name.astype(str).isin(done)].reset_index(drop=True)
    chunks = [s.iloc[i:i + size] for i in range(0, len(s), size)]
    print('stars', len(s), 'chunks', len(chunks), flush=True)
    t0 = time.time()
    with open(outp, 'a') as f:
        if f.tell() == 0:
            f.write('name,' + ','.join(FIELDS) + '\n')
        with ThreadPoolExecutor(W) as ex:
            for k, ft in enumerate(as_completed([ex.submit(chunk_job, c) for c in chunks])):
                c, d, err = ft.result()
                if err:
                    print('FAILED chunk', err, flush=True); continue
                names = c.name.astype(str).values
                got = set()
                for idx, g in d.groupby('cntr_01'):
                    name = names[int(idx) - 1]
                    for r in epochs(g):
                        f.write(name + ',' + ','.join(f'{r[k2]:.5f}' if k2 in r and r[k2] == r[k2] else '' for k2 in FIELDS) + '\n')
                        got.add(name)
                for name in names:
                    if name not in got:
                        f.write(name + ',' + ',' * (len(FIELDS) - 1) + '\n')
                f.flush()
                print(f'chunk {k+1}/{len(chunks)} rows {len(d)} t={time.time()-t0:.0f}', flush=True)
