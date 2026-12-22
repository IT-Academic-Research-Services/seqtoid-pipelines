#!/usr/bin/env python3
"""Independent saved-contig reassignment oracle. No Rust helpers or old refined outputs."""
import argparse, collections, json, math
from pathlib import Path
p=argparse.ArgumentParser()
p.add_argument('--base',required=True,type=Path);p.add_argument('--mapping',required=True,type=Path)
p.add_argument('--output',required=True,type=Path);p.add_argument('--db',required=True,choices=['nt','nr'])
a=p.parse_args();prefix='gsnap' if a.db=='nt' else 'rapsearch2'
assert (a.output/'COMPLETE.json').exists(),'Rust replay did not complete'

def rows(path):
    with open(path) as f:
        for n,line in enumerate(f,1):
            fields=line.rstrip('\r\n').split('\t')
            if fields==['']:raise ValueError(f'Empty row {path}:{n}')
            yield fields

def keyed(path):
    result={}
    for f in rows(path):
        if f[0] in result:raise ValueError(f'Duplicate key {f[0]} in {path}')
        result[f[0]]=f
    return result

clusters={}
with open(a.base/'duplicate_cluster_sizes.tsv') as f:
    assert f.readline().rstrip('\r\n')=='representative read id\tcluster size'
    for line in f:
        key,value=line.rstrip('\r\n').split('\t');assert key not in clusters
        clusters[key]=int(value);assert clusters[key]>0

def weight(key):
    if key in clusters:return clusters[key]
    if key.endswith(('/1','/2')) and key[:-2] in clusters:return clusters[key[:-2]]
    raise ValueError('Missing cluster metadata '+key)

summary=keyed(a.base/f'{prefix}.hitsummary.tab')
original_m8=keyed(a.base/f'{prefix}.deduped.m8')
assert summary.keys()==original_m8.keys(),'Initial M8/summary key sets differ'
accessions={};lineages={}
for key,f in summary.items():
    assert len(f)==7
    if a.db=='nt':assert key.endswith(('/1','/2'))
    lin=tuple(map(int,f[4:7]));taxid=int(f[2])
    if taxid in lineages:assert lineages[taxid]==lin,'Conflicting lineage'
    lineages[taxid]=lin
    if f[3]!='-' and lin[1]>0:
        if f[3] in accessions:assert accessions[f[3]]==lin,'Conflicting accession taxonomy'
        accessions[f[3]]=lin
for lin in accessions.values():
    if lin[0] in lineages:assert lineages[lin[0]]==lin,'Conflicting species lineage'
    lineages[lin[0]]=lin

def clean(acc):return acc.lstrip('>').strip().split('.')[0]
# Independent numeric representation of BLAST rows, preserving first accession.
contigs={};contig_lineage={};misses=0
for f in rows(a.base/'assembly'/f'{prefix}.blast.top.m8'):
    assert len(f)==(14 if a.db=='nt' else 12)
    acc=clean(f[1]);lin=accessions.get(acc)
    if lin is None:misses+=1;continue
    contig_lineage[f[0]]=lin
    row=[f[0],acc,float(f[2]),int(f[3]),int(f[4]),int(f[5]),int(f[6]),int(f[7]),int(f[8]),int(f[9]),float(f[10]),float(f[11]),int(f[12]) if len(f)>12 else 0,int(f[13]) if len(f)>13 else 0]
    if f[0] not in contigs:contigs[f[0]]=row;continue
    curr=contigs[f[0]];n=curr[3]+row[3]
    if n:
        curr[2]=(curr[2]*curr[3]+row[2]*row[3])/n
        curr[10]=(curr[10]*curr[3]+row[10]*row[3])/n
    for i in [3,4,5,11]:curr[i]+=row[i]
    for i in [6,8]:curr[i]=min(curr[i],row[i])
    for i in [7,9]:curr[i]=max(curr[i],row[i])
with open(a.mapping) as f:mapping=json.load(f)['read2contig']
initial=summary if a.db=='nt' else {}
updated={};added={};blast={}
for key,contig in mapping.items():
    assert key.endswith(('/1','/2'))
    if contig not in contigs:continue
    row=contigs[contig];acc=row[1];lin=accessions[acc]
    if key in initial:
        hit=initial[key].copy();hit[2]=str(lin[0]);target=updated
    else:
        hit=[key,'1',str(lin[0]),acc,*map(str,lin)];target=added
    target[key]=hit+[contig,acc,*map(str,lin)]
    blast[key]=[key,*row[1:]]
expected_hits={k:v.copy() for k,v in initial.items()};expected_hits.update(updated);expected_hits.update(added)
expected_m8={k:v for k,v in original_m8.items()} if a.db=='nt' else {}
expected_m8.update(blast)
# All contig-mapped initial reads with usable tops are rewritten; additions appended.
failures=[]
def compare(label,expected,observed,equal=lambda x,y:x==y):
    diffs=[k for k in expected.keys()|observed.keys() if k not in expected or k not in observed or not equal(expected[k],observed[k])]
    print(f'{label}: expected {len(expected)} observed {len(observed)} differences {len(diffs)}')
    for key in sorted(diffs,key=str)[:10]:print(' ',key,'expected',expected.get(key),'observed',observed.get(key))
    if diffs:failures.append(label)
compare('updated records',updated,keyed(a.output/'updated.tsv'))
compare('added records',added,keyed(a.output/'added.tsv'))
compare('contig lineage',{k:[k,*map(str,v)] for k,v in contig_lineage.items()},keyed(a.output/'contig_lineage.tsv'))
compare('refined summary',expected_hits,keyed(a.output/'refined.hitsummary.tab'))
# Rewritten M8 is intentionally formatted to 2 decimal pident, 1 decimal bitscore,
# and 2-decimal scientific evalue by production serialization. Compare numeric
# fields after that documented serialization, not binary float equality.
def serialized(row):
    r=list(row);r[2]=float(f'{float(r[2]):.2f}');r[10]=float(f'{float(r[10]):.2e}');r[11]=float(f'{float(r[11]):.1f}');return r
blast={k:serialized(v) for k,v in blast.items()}
expected_m8.update(blast)
def m8_equal(x,y):
    if x[:2]!=y[:2] or len(x)!=len(y):return False
    return all(math.isclose(float(i),float(j),rel_tol=1e-12,abs_tol=1e-300) for i,j in zip(x[2:],y[2:]))
compare('read BLAST M8',blast,keyed(a.output/'read_blast.m8'),m8_equal)
compare('refined M8',expected_m8,keyed(a.output/'refined.m8'),m8_equal)
# Positive-rank count conservation. Negative placeholder taxa and alignment
# metric averages are explicitly outside this comparator's count assertions.
expected_counts=collections.defaultdict(lambda:[0,0])
for key,f in expected_hits.items():
    level=int(f[1]);taxid=int(f[2]);lin=lineages.get(taxid)
    if lin is None:continue
    for rank,taxon in enumerate(lin,1):
        if rank>=level and taxon>0:
            expected_counts[(rank,taxon)][0]+=1;expected_counts[(rank,taxon)][1]+=weight(key)
observed_counts={};metadata_anomalies=0
with open(a.output/'counts.jsonl') as f:
    for line in f:
        v=json.loads(line)
        if v['tax_id']>0:
            key=(v['tax_level'],v['tax_id']);assert key not in observed_counts
            observed_counts[key]=[v['unique_count'],v['nonunique_count']]
        if any(str(x).startswith('NODE_') for x in (v.get('source_count_type') or [])):metadata_anomalies+=1
compare('positive-rank unique/weighted counts',dict(expected_counts),observed_counts)
print('Scope:', 'NT existing-hit updates + additions + unchanged reads' if a.db=='nt' else 'NR additions only; legacy read assignments NOT replayed')
print('Top rows skipped for missing accession taxonomy:',misses)
print('Count rows with contig IDs in source_count_type (separate metadata issue):',metadata_anomalies)
print('Not checked: negative placeholder taxids, metric averages, merged NT/NR precedence, BLAST top selection, full taxonomy-reference correctness.')
raise SystemExit(1 if failures else 0)
