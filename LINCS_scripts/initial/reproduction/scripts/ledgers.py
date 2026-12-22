"""Produce joined audit ledgers from the numbered tables and extensions. Uses local files only."""
from pathlib import Path
import sys, hashlib,csv, json, argparse, collections, re
P=Path(__file__).resolve().parent
BASE=P.parent
def need(t,s):
    if not t:raise ValueError(s)
def rows(path):
    with path.open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def unique(items,field):
    v={x[field]:x for x in items}
    need(len(v)==len(items),'Ambiguous key '+field)
    return v
def save(p,ls):
    header=list(ls[0])
    with p.open('x',encoding='utf-8',newline='')as f:
        wr=csv.DictWriter(f,fieldnames=header,delimiter='\t',lineterminator='\n');wr.writeheader()
        for row in ls:
            need(list(row)==header and not any(str(v).startswith(('=','-','+','@'))for v in row.values()),'Invalid entry')
            wr.writerow(row)
def main(dest,tables,plates,extra,terms,verify):
    need(not dest.exists(),'Use a new directory')
    def s(i):
        f,=tables.glob(f'S{i:02d}_*.csv')
        return rows(f)
    keys=unique(s(2),'file_key')
    urls=unique(s(3),'file_key')
    H=unique(s(6),'profile')
    C=unique(s(4),'profile')
    B=unique(s(12),'profile')
    full=unique(s(11),'profile')
    src=json.loads((BASE/'inputs/control_sources.json').read_bytes())
    matcher=unique(src['files']+src['block_files'],'url')
    units=unique(rows(plates/'rna_records.csv'),'profile')
    ext=unique(rows(extra/'profile_scope.csv'),'profile')
    required=unique(s(34),'local_layout')
    need(set(keys)==set(urls) and len({z['public_url']for z in urls.values()})==163,'Addresses')
    need(len(set(H)|set(C)|set(B)|set(full))==452,'Unique profile count')
    history=unique(s(5),'file_key')
    frows=[];prows=[];current_export={}
    for filekey in sorted(keys):
        f=keys[filekey];url=urls[filekey]['public_url'];panel=f['panel']
        islocal=panel!='HX'
        record=matcher.get(url)
        need((record is not None)==islocal,'File provenance')
        past=[u for u in H if H[u]['file_key']==filekey]
        if islocal:
            ids=record['profiles']
            need(len(ids)==int(f['selected']) and record['sha256']==f['sha256'] and record['panel']==panel,'Current file evidence')
            current_export['exports/'+url.rsplit('/',1)[1]]=(url,f['bytes'],filekey)
        else:ids=past
        if filekey in history:need(history[filekey]['status']==f['original_request'],'Historical selection')
        if not ids:need(f['original_request']=='HTTP 403' and f['sha256']=='NA','Unresolved selection')
        need(set(past).issubset(set(ids)) and len(ids)==len(set(ids)),'Profile identity')
        if ids and past:need(len(past)==int(f['previously_compared']),'Earlier counts')
        checked=miss=unknown=both=nfull=nblock=0
        for u in sorted(ids):
            r=C.get(u,{});prior=H.get(u,{});target=ext.get(u,{});meta=units.get(u,{})
            reason='NA';n=0;direct=integer=errors='NA';kind='outside_current_panel'
            if r:
                need(filekey==r['file_key'],'Control key')
                kind=r['state']
                if kind=='integer':
                    n=12328
                    direct,integer,errors=r['max_displayed'],r['max_integer'],r['n_displayed']
                    need(float(direct)>1e-5 and float(integer)<=1e-5,'Ordering check')
                elif kind=='missing_local_vector':
                    miss+=1
                    need(meta['eligible']=='0','MF metadata')
                    reason='source_qc_failed' if meta['qc_pass']=='0' else 'outside_eligible_plates'
                elif kind=='absent_source_id':
                    unknown+=1
                    need(r['finite']=='0','Blank source')
                    reason='blank_export_and_id_absent'
                else:raise ValueError('Unclassified control')
            elif target:
                kind='displayed_knockout';n=int(target['checked_features'])
                if u in B:
                    need(filekey==B[u]['file_key'],'Target key')
                    reason=B[u]['reason'];direct=target['max_full_error'] if n==12328 else B[u]['max_error']
                else:
                    direct=full[u]['max_displayed'];integer=full[u]['max_integer']
                    need(direct==target['max_full_error'],'Full knockout')
                need(float(direct)<=1e-6,'Target mismatch')
                errors='0'
            else:need(prior and panel=='HX','Unidentified source')
            if n>0:
                checked+=1
                if n==12328:nfull+=1
                elif n==1000:nblock+=1
                else:raise ValueError('Feature scope')
                if prior:
                    both+=1
                    need((direct,integer)==(prior['max_displayed'],prior['max_integer']),'Original comparison')
            prows.append(dict(file_key=filekey,panel=panel,profile=u,current_status=kind,
                current_genes_tested=n,current_max_displayed=direct,current_max_integer=integer,
                current_entries_over_displayed_tolerance=errors,
                historical_comparison=int(bool(prior)),historical_max_displayed=prior.get('max_displayed','NA'),
                historical_max_integer=prior.get('max_integer','NA'),both_numerically_compared=int(bool(n and prior)),
                rna_plate=meta.get('rna_plate','NA'),position=meta.get('coordinate','NA'),source_qc_pass=meta.get('qc_pass','NA'),
                eligible_plate=meta.get('plate_in_frame','NA'),reason_or_block_flag=reason))
        need(not islocal or int(f['rechecked'])==checked,'File comparison count')
        frows.append(dict(file_key=filekey,panel=panel,role=f['role'],body='replayed' if islocal else 'earlier_only' if ids else 'unresolved',
            original_request=f['original_request'],bytes=f['bytes'],sha256=f['sha256'],selected_columns=f['selected'],
            historical_profiles=len(past),current_accessible=checked,current_12328=nfull,current_1000_only=nblock,
            overlap_with_historical=both,no_vector=miss,blank_no_id=unknown,distinct_compared=len(past)+checked-both if ids else 'NA',public_url=url))
    need(len(current_export)==146 and len(prows)==len(unique(prows,'profile'))==452,'File and profile ledgers')
    controls=[u for u in frows if u['role']=='control']
    need([sum(r[k]for r in controls)for k in ('current_accessible','current_12328','historical_profiles','overlap_with_historical','no_vector','blank_no_id')]==[302,302,54,23,26,6],'Current and historical accounting')
    need(sum(f['current_12328']for f in frows)==313 and sum(f['current_1000_only']for f in frows)==77,'Target coverage')
    need(sum(f['distinct_compared']for f in controls if f['body']!='unresolved')==333,'Union')
    src33={r['name']:r['value']for r in s(33)}
    members={f:('dex-benchmark-main/'+('L1000_data/'if f.endswith('.tsv')else 'Benchmarking_L1000_DEG_Methods/')+f)for f in ['L1000_Controls.tsv','NR1I2_L1000_CRISPRKO_data.tsv','benchmarking_deg_NR1I2_L1000_CRISPR_KO_batch.ipynb']}
    inv=[]
    def add(part,f,d,where,a='NA',b='NA',member='NA',key='NA',size='NA'):
        need(re.fullmatch('[a-f0-9]{64}',d) and where.startswith('https://'),'Expected a public resource')
        inv.append(dict(scope=part,local_layout=f,sha256=d,file_key=key,url=where,start_inclusive=a,end_inclusive=b,
                       archive_member=member,bytes=int(b)-int(a)+1 if a!='NA'else size))
    for f,r in sorted(required.items()):
        h=r['sha256'];name=f.split('/')[-1]
        if f.startswith('auxiliary/'):
            need(h==src33[name],'Auxiliary digest')
            if name in members:add('core',f,h,src33['Archive'],member=members[name])
            else:add('core',f,h,src33['Reference annotation'])
        if f.startswith('exports/'):
            where,n,k=current_export[f];need(keys[k]['sha256']==h,'File digest')
            add('core',f,h,where,key=k,size=n)
        if f.startswith('ranges/'):
            a,b=map(int,name.split('.')[0].split('_'))
            add('core',f,h,src[f.split('/')[1]]['url'],a,b)
    need(len(inv)==787,'Core manifest')
    for r in rows(extra/'block_inventory.csv'):add('additional_block',r['path'],r['sha256'],r['matrix'],r['start_inclusive'],r['end_inclusive'])
    for r in rows(terms/'term_input.csv'):add('term_library',r['path'],r['sha256'],r['url'],size=r['bytes'])
    need(len(unique(inv,'local_layout'))==800,'Source manifest')
    dest.mkdir(parents=True)
    for name,l in [('Files',frows),('Profiles',prows),('Source_inputs',inv)]:
        path=dest/(name+'.tsv')
        save(path,l)
        if verify:need(path.read_bytes()==(verify/path.name).read_bytes(),'Derived inventory differs')
    print('PASS. Joined 163 file addresses, 452 distinct profiles and 800 source items. Seven unresolved requests have no assigned profile identifiers.')
if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--out',type=Path,required=True)
    a.add_argument('--tables',type=Path,default=BASE/'outputs');a.add_argument('--verify',type=Path)
    for k,t in [('plates','Plate_sensitivity'),('extra','Block_sensitivity'),('terms','Term_sensitivity')]:
        a.add_argument('--'+k,type=Path,default=BASE.parent/'supplement'/t)
    x=a.parse_args()
    main(x.out,x.tables,x.plates,x.extra,x.terms,x.verify)
