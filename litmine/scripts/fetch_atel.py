"""Fetch every ATel (1..N) politely (~1 req/s), keep parsed text only. Resumable.
Output: data/atel.jsonl  {n,title,authors_line,date,subjects,referred_by,body}"""
import json, os, re, sys, time, html
import requests
N = int(sys.argv[1]) if len(sys.argv) > 1 else 18195
out = 'data/atel.jsonl'
done = set()
if os.path.exists(out):
    for l in open(out):
        try: done.add(json.loads(l)['n'])
        except Exception: pass
S = requests.Session(); S.headers['User-Agent'] = 'seti-litmine research script (python-requests)'
def txt(s): return html.unescape(re.sub(r'<[^>]+>', ' ', s)).replace('\xa0', ' ').strip()
f = open(out, 'a'); miss = 0
for n in range(1, N + 1):
    if n in done: continue
    for a in range(4):
        try:
            r = S.get(f'https://www.astronomerstelegram.org/?read={n}', timeout=60); break
        except Exception as e:
            time.sleep(10 * (a + 1))
    else:
        print('fail', n, flush=True); continue
    h = r.text
    m = re.search(r'<h1 class="title">(.*?)</h1>', h, re.S)
    if not m: miss += 1; f.write(json.dumps({'n': n, 'missing': True}) + '\n'); time.sleep(1); continue
    sub = re.search(r'<p class="subjects">(.*?)</P>', h, re.S | re.I)
    ref = re.search(r'<div id="references">(.*?)</div id="references">', h, re.S)
    au = re.search(r'</h1></CENTER>(.*?)<div id="subjects">', h, re.S)
    body = re.search(r'</div id="references">(.*?)<div id="right">', h, re.S) or re.search(r'</div id="subjects">(.*?)<div id="right">', h, re.S)
    d = re.search(r'on (\d{1,2} \w{3} \d{4}); (\d\d:\d\d) UT', h)
    rec = dict(n=n, title=txt(m.group(1)), authors_line=txt(au.group(1))[:600] if au else '',
               date=d.group(1) if d else '', subjects=txt(sub.group(1)).replace('Subjects:', '').strip() if sub else '',
               referred_by=[int(x) for x in re.findall(r'read=(\d+)', ref.group(1))] if ref else [],
               body=re.sub(r'\s+', ' ', txt(re.sub(r'<script.*?</script>', '', body.group(1), flags=re.S))) if body else '')
    f.write(json.dumps(rec) + '\n'); f.flush()
    if n % 250 == 0: print(n, 'missing so far', miss, flush=True)
    time.sleep(1.0)
print('finished', N, 'missing', miss, flush=True)
