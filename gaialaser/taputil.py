import subprocess, time, csv, io
def tap(q, tries=6, fmt='csv'):
    for k in range(tries):
        r = subprocess.run(['curl', '-s', '-m', '300', 'https://gea.esac.esa.int/tap-server/tap/sync', '--data-urlencode', 'REQUEST=doQuery',
                            '--data-urlencode', 'LANG=ADQL', '--data-urlencode', f'FORMAT={fmt}', '--data-urlencode', 'QUERY=' + q],
                           capture_output=True, text=True)
        out = r.stdout
        if out and not out.lstrip().startswith('<'):
            return list(csv.DictReader(io.StringIO(out)))
        if 'Cannot parse' in out:
            raise ValueError(out[:600])
        time.sleep(30 * (k + 1))
    raise RuntimeError('TAP failed: ' + out[:300])
