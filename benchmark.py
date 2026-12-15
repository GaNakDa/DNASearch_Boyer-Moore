"""Run: python benchmark.py --source PATH --repeats 5. Standard library only."""
import argparse, csv, hashlib, itertools, json, platform, random, shutil, statistics, sys, time
from datetime import datetime
from pathlib import Path
from boyer_moore import search_text as boyer_moore, search_text_counted as boyer_moore_counted

def reference(t,p):
    if not p: return list(range(len(t)+1))
    result, start = [], 0
    while True:
        k = t.find(p,start)
        if k < 0: return result
        result.append(k)
        start = k+1

def tests():
    total = 0
    def check(t,p):
        nonlocal total
        expected = reference(t,p)
        assert boyer_moore(t,p) == expected, (t,p)
        assert boyer_moore_counted(t,p).positions == expected, (t,p)
        total += 1
    texts = [''.join(x) for n in range(8) for x in itertools.product('AC',repeat=n)]
    patterns = [''.join(x) for n in range(6) for x in itertools.product('AC',repeat=n)]
    for t in texts:
        for p in patterns: check(t,p)
    rng = random.Random(20261103)
    for _ in range(2000):
        t = ''.join(rng.choices('ACGT',k=rng.randrange(201)))
        p = ''.join(rng.choices('ACGT',k=rng.randrange(81)))
        check(t,p)
    for unit in ['A','AC','ACGT']:
        t = (unit*200)[:200]
        for m in [1,4,8,16,32,64,128,200,201]:
            p = (unit*201)[:m]
            check(t,p); check(t,'T'+p[1:]); check(t,p[:-1]+'T')
    # Exact counts expose repeated/missed comparisons in the main loop.
    assert boyer_moore_counted('A'*100,'A'*32).search_comparisons == 69*32
    assert boyer_moore_counted('A'*100,'A'*31+'C').search_comparisons == 69
    assert boyer_moore_counted('A'*100,'C'+'A'*31).search_comparisons == 96
    return total

def conditions():
    for source in ['random','ecoli']:
        for n in [100000,500000,1000000,2000000,4000000]:
            for p in range(1,4):
                yield 1,source,n,32,f'p{p:02}',f'text_{source}_n{n}.txt',f'pattern_{source}_p{p:02}_m32.txt'
    for source in ['random','ecoli']:
        for m in [4,8,16,32,64,128,256,512,1000]:
            for p in range(1,4):
                yield 2,source,1000000,m,f'p{p:02}',f'text_{source}_n1000000.txt',f'pattern_{source}_p{p:02}_m{m}.txt'
    for source in ['A','AC','ACGT']:
        for n in [10000,20000,70000]:
            for kind in ['end_mismatch','start_mismatch','many_matches']:
                yield 3,source,n,32,kind,f'text_repeat_{source}_n{n}.txt',f'pattern_{source}_{kind}.txt'

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--source',type=Path,default=Path(__file__).parent/'data')
    ap.add_argument('--repeats',type=int,default=5)
    args = ap.parse_args()
    if args.repeats < 1: ap.error('repeats must be positive')
    root = Path(__file__).parent
    output = root/'results'; output.mkdir(exist_ok=True)
    data = root/'data'; data.mkdir(exist_ok=True)
    manifest, cache = {}, {}
    cases = list(conditions()); assert len(cases)==111
    for name in sorted({name for c in cases for name in c[-2:]}):
        src = args.source/name
        raw = src.read_bytes()
        text = raw.decode('ascii')
        # No stripping or substitution: the supplied bytes are the input.
        assert set(text) <= set('ACGT'), f'Non-DNA character in {name}'
        if src.resolve() != (data/name).resolve(): shutil.copyfile(src,data/name)
        cache[name] = text
        manifest[name] = {'bytes':len(raw),'sha256':hashlib.sha256(raw).hexdigest()}
    duplicates = {}
    for base in ['text_ecoli_n1000000','text_random_n1000000']+[f'pattern_{s}_p{p:02}_m32' for s in ['ecoli','random'] for p in range(1,4)]:
        for path in args.source.glob(base+' (*).txt'):
            assert path.read_bytes() == (args.source/(base+'.txt')).read_bytes(), f'Different duplicate: {path}'
            duplicates[path.name] = 'identical'
    test_count = tests()
    print(f'Tests passed: {test_count}',flush=True)
    rows = []
    for index,(exp,source,n,m,kind,tn,pn) in enumerate(cases,1):
        t,p = cache[tn],cache[pn]
        assert len(t)==n and len(p)==m
        expected = reference(t,p)
        measured = boyer_moore_counted(t,p)
        assert measured.positions == expected
        assert boyer_moore(t,p) == expected # warm-up, excluded from timing
        samples = []
        for _ in range(args.repeats):
            start = time.perf_counter_ns()
            actual = boyer_moore(t,p)
            stop = time.perf_counter_ns()
            assert actual == expected
            samples.append((stop-start)/1e6)
            del actual
        row = dict(condition_id=f'E{exp}_{source}_n{n}_m{m}_{kind}',algorithm='Boyer-Moore',experiment=exp,source=source,n=n,m=m,pattern_id=kind,text_file=tn,pattern_file=pn,match_count=len(expected),correct=True,repeats=args.repeats,mean_ms=statistics.mean(samples),stdev_ms=statistics.stdev(samples) if len(samples)>1 else 0,min_ms=min(samples),max_ms=max(samples),preprocessing_comparisons=measured.preprocessing_comparisons,search_comparisons=measured.search_comparisons,total_comparisons=measured.preprocessing_comparisons+measured.search_comparisons,alignments=measured.alignments,mean_shift=measured.total_shift/measured.alignments if measured.alignments else 0,positions_sha256=hashlib.sha256(json.dumps(expected,separators=(',',':')).encode()).hexdigest())
        row.update({f'run_{i+1}_ms':x for i,x in enumerate(samples)})
        rows.append(row)
        if index%10==0 or index==111: print(f'{index}/111 verified and measured',flush=True)
    with (output/'boyer_moore_results.csv').open('w',encoding='utf-8-sig',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    metadata = dict(measured_at=datetime.now().astimezone().isoformat(),python=sys.version,platform=platform.platform(),processor=platform.processor(),timer='perf_counter_ns',timing='preprocessing + search + result allocation; no counters; I/O and verification excluded; 1 warmup per condition',repeats=args.repeats,tests_passed=test_count,conditions_passed=len(rows),duplicates_checked=duplicates,data_manifest=manifest)
    (output/'metadata.json').write_text(json.dumps(metadata,ensure_ascii=False,indent=2),encoding='utf-8')
    print('DONE',flush=True)
if __name__=='__main__': main()
