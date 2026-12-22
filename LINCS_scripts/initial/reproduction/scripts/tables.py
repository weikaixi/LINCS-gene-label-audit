"""Reproduce the supplemental tables from the supplied profile and calibration records."""
import csv,math,hashlib,sys,json,statistics,itertools,re,argparse
from pathlib import Path
from collections import Counter,defaultdict
HERE=Path(__file__).resolve().parent
BASE=HERE.parent
sys.path.insert(0,str(HERE))
from test_audit import cases
from verify_sources import inventory
def read(n):return json.loads((BASE/'inputs'/(n+'.json')).read_bytes())
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def need(x,msg):
    if not x:raise ValueError(msg)
def quantile(z,q):
    vals=sorted(z); k=q*(len(z)-1);i=int(k)
    return vals[i]+(k-i)*(vals[min(i+1,len(vals)-1)]-vals[i])
med=statistics.median
def make(out):
    out.mkdir(parents=True,exist_ok=False)
    info=read('reanalysis_info')
    for f,d in info['summary_digests'].items():need(sha(BASE/'inputs'/f)==d,'Stored result differs '+f)
    meta={}
    def table(key,h,arr):
        a=list(arr);h=h.split()
        need(len(a)>0 and all(len(z)==len(h) for z in a),key+' shape')
        need(len(set(h))==len(h),'Duplicate fields')
        p=out/(key+'.csv')
        with p.open('x',encoding='utf-8',newline='') as f:
            w=csv.writer(f,lineterminator='\n');w.writerow(h)
            for record in a:w.writerow(['NA' if v is None or v=='' else v for v in record])
        meta[key]=[len(a),len(h),sha(p)]
    h=read('lincs_records');s=read('control_sources')
    r=read('control_results');v=read('comparator_results');b=read('calibration')
    pl=read('perturbation_frame');se=read('selection')
    src=s['files']+s['block_files'];ids={z['url']:z for z in src}
    need(len(ids)==len(src)==146,'File identity')
    fkey={z['url']:z['panel']+'%03d'%i for j in ('MF','CG','NB','TR','TB') for i,z in enumerate(sorted((z for z in src if z['panel']==j),key=lambda x:x['url']),1)}
    old1={z['url']:z for z in h['plates']};archived={q['profile']:q for z in h['plates'] for q in z.get('profiles',[])}
    overlaps={q['profile']:q for q in h['overlaps']}
    for z in h['plates']:
        if z['url'] in ids:need(z['sha256']==ids[z['url']]['sha256'],'Historical hash')
        else:fkey[z['url']]='HX'+z['plate'].split('_')[0][3:]
    master={}
    for z in src:
        for u in z['profiles']:
            need(u not in master,'Duplicate profile');master[u]=fkey[z['url']]
    for z in h['plates']:
        for q in z.get('profiles',[]):
            u=q['profile'];need(u not in master or master[u]==fkey[z['url']],'Historical reconciliation')
            master[u]=fkey[z['url']]
    profiles={z[0]:z for z in r['profiles']};ok={u:z for u,z in profiles.items() if z[2]=='integer'}
    need(len(profiles)==334 and len(ok)==302,'Control records')
    need(set(overlaps)==(set(archived)&set(ok)) and len(overlaps)==23,'Overlap IDs')
    status=Counter(z[2] for z in r['profiles'])
    def cell(u):return u.split('_')[1].split('.')[0]
    def batch(u):return u.split('_X')[0]
    def counts(group):
        units=[x for u,x in profiles.items() if group(x)]
        a=[x for x in units if x[5] is not None]
        return [len({master[z[0]] for z in units}),len(units),len(a),sum(z[2]=='missing_local_vector' for z in units),
                sum(z[2]=='absent_source_id' for z in units),sum(x[6] for x in a),12328*len(a),sum(x[7] for x in a)]
    table('S01_coverage','group label files columns tested uncached absent above_displayed values above_integer',
          [['Panel',k,*counts(lambda x:x[1]==k)] for k in ('MF','CG','NB')]+[['All','Distinct',*counts(lambda x:True)]]+
          [['Cell group',k,*counts(lambda x:cell(x[0])==k)] for k in sorted(set(cell(u) for u in profiles))])
    files=[];links=[];ledger=[];file_all=sorted(fkey,key=lambda url:fkey[url])
    for url in file_all:
        f=ids.get(url);hist=old1.get(url);k=fkey[url];digest=(f or hist).get('sha256');u=(f or hist).get('bytes')
        codes=f['profiles'] if f else [p['profile'] for p in hist.get('profiles',[])]
        panel=f['panel'] if f else 'HX';tag=('served' if hist and hist.get('sha256') else 'HTTP 403') if hist else 'outside'
        role='control' if panel not in ('TR','TB') else 'knockout'
        included=[q for q in codes if q in ok] if role=='control' else codes
        files.append([k,panel,role,tag,u,len(codes) if digest else None,len(included) if f else None,
                      len([q for q in codes if q in archived]) if digest else None,digest])
        links.append([k,url])
    table('S02_files','file_key panel role original_request bytes selected rechecked previously_compared sha256',files)
    table('S03_urls','file_key public_url',links)
    for u,z in sorted(profiles.items()):
        role='replayed' if u in overlaps else ('record_only' if u in archived else 'outside')
        ledger.append([master[u],u,cell(u),z[2],role,z[3],z[4],z[5],z[6],z[7],z[8],z[9],z[10],z[11]])
    table('S04_columns','file_key profile cell_group state in_prior finite max_displayed max_integer n_displayed n_integer n_displayed_tight max_sorted rms_displayed max_inverse',ledger)
    histreq=[];historical=[]
    for z in h['plates']:
        k=fkey[z['url']];ps=z.get('profiles',[])
        histreq.append([k,z['plate'],z['well'],'served' if ps else 'HTTP 403',len(ps) if ps else None,
                        int(z['label_column_equals_authoritative_row_order']) if ps else None,sum(q['profile'] in overlaps for q in ps) if ps else None])
        for x in ps:
            u=x['profile'];q=overlaps.get(u)
            if q:need(q['same_reported_values'] and x['H_A_max_abs_diff']==q['H_A_max_abs_diff']==ok[u][4] and x['H_B_max_abs_diff']==q['H_B_max_abs_diff']==ok[u][5],'Historical maxima')
            historical.append([k,u,x['genes_compared'],x['H_A_max_abs_diff'],x['H_B_max_abs_diff'],'replayed' if q else ('uncached_vector' if u in profiles else 'outside_cache')])
    table('S05_requests','file_key plate well status tested labels_match replayed',histreq)
    table('S06_historical','file_key profile genes max_displayed max_integer current_check',historical)
    table('S07_axes','matrix genes unique_ids lexical numeric moved sha256',[[n,*v1] for n,v1 in zip(['Control','Knockout'],b['axis'])])
    table('S08_within','profile displayed_id matched_id absolute_diff exact feature_class',b['small'])
    table('S09_landmarks','profile worst_direct_id at_position_id worst_integer_row_id max_displayed_landmark n_displayed_landmark max_integer_landmark rho_full rho_landmark',v['landmark_detail'])
    table('S10_mismatch','exported_profile reference_profile max_displayed max_integer identical_source',r['swapped'])
    table('S11_anchors','profile max_displayed max_integer n_displayed zero_based_source_index',r['targets'])
    reasons={z['profile_id']:' + '.join(z['exclusion_reasons']) for z in se['reasons']}
    need(set(reasons)=={u for u,b1 in s['block_eligible'].items() if not b1},'QC exclusions')
    table('S12_targets','file_key profile target eligible genes max_error above_limit max_landmark reason',[[master[u],u,t,l,g,e,n,el,reasons.get(u,'included')] for u,ba,t,l,g,e,n,el,k in v['perturbation_checks']])
    table('S13_target_frame','name exact_terms matching_files',[[k,' / '.join(l),n] for k,(l,n) in sorted(pl['aliases'].items())])
    table('S14_metadata','file_key signature_uuid target matched_term signature_level date_recorded unpacked_sha256',
          [[fkey[q['export_url']],q['signature_key'],q['source_label'],q['queried_alias'],q['signature_level'],q['signature_date'],q['export_unpacked_sha256']] for q in pl['matches']])
    ff={a['url'].rsplit('/',1)[1][:-7]:fkey[a['url']] for a in s['block_files']}
    table('S15_profiles','file_key batch target subset genes target_n control_n n_features rho_displayed rho_source delta_rho rms_displayed rms_source',[[ff[z[0]],*z[1:]] for z in v['comparisons']])
    table('S16_contrasts','file_key batch target subset genes target_n control_n n_features k rho sign_changes overlap displayed_tie source_tie',[[ff[z[0]],*z[1:]] for z in v['contrast']])
    per=[]
    for subset in ('all','eligible'):
        for genes,n in [('block',100),('block_landmarks',20)]:
            for bat in sorted(v['source_controls_by_batch']):
                a=[z for z in v['comparisons'] if z[3:5]==[subset,genes] and z[1]==bat]
                q=[z for z in v['contrast'] if z[3:5]==[subset,genes] and z[1]==bat and z[8]==n]
                need(len(a)==len(q)>0,'Batch panel')
                per.append([bat,subset,genes,len(a),sum(z[5] for z in a),a[0][6],med(z[8] for z in a),med(z[9] for z in a),med(z[9] for z in q),n,med(z[11] for z in q)])
    table('S17_batches','batch subset genes files target_n control_n rho_displayed rho_source contrast_rho k overlap',per)
    table('S18_display','profile symbol printed tolerance error_export error_displayed error_integer match_export match_displayed match_integer',r['display'])
    table('S19_means','features order genes pearson spearman rms',b['mean_agreement'])
    method={'published_fc_recipe':'ratio','welch_t':'Welch','wilcoxon_ranksum':'rank sum'}
    table('S20_scores','precision method k rho signs upper lower pooled opposite inverse_delta inverse_nonzero',[[z[0],method[z[1]],*z[2:]] for z in r['scores']])
    table('S21_ties','precision method order tail ahead tied slots not_selected',[[z[0],method[z[1]],*z[2:]] for z in r['ties']])
    table('S22_membership','precision method symbol displayed source',[[z[0],method[z[1]],*z[2:]] for z in r['extremes']])
    plans=[]
    for method in ('ratio','welch'):
        for design in ('observed','split','same_four','same_five','permuted'):
            x=[z for z in b['calibration'] if z[4]==method and z[0]==design]
            y=[z[5] for z in x]
            plans.append([method,design,len(x),min(y),quantile(y,.025),med(y),quantile(y,.975),max(y),med(z[6] for z in x),med(z[7] for z in x)])
    table('S23_calibration','method design runs min_overlap q025 median q975 max_overlap same_tail_median rho_median',plans)
    table('S24_runs','design run control_a control_b method pooled same_tail rho max_tie',b['calibration'])
    table('S25_partitions','run four_wells profiles_a profiles_b',b['split_keys'])
    table('S26_spot_checks','landmarks design columns displayed_only numeric_only both neither',v['order_tests'])
    table('S27_landmark_order','rank gene_id',enumerate(v['ordered_landmarks'],1))
    table('S28_example','reference x_center y_center count',v['example_bins'])
    table('S29_software','record_type area example expected observed',cases)
    table('S30_ranges','matrix start end bytes sha256',[[key,a,b1,b1-a+1,d] for key,a,b1,d in sorted(set((i,l,h1,d) for i,l,h1,d in __import__('verify_sources').ranges()))])
    table('S31_catalogue','cell_group eligible_files eligible_batches selected',b['catalogue']['cg_eligible'])
    table('S32_groups','profile well',[[q,q.rsplit(':',1)[1]] for q in r['ctr']])
    table('S33_sources','name value',[
        ['Control matrix',s['control']['url']],['Control ETag',s['control']['etag'].strip('"')],['Knockout matrix',s['target']['url']],['Knockout ETag',s['target']['etag'].strip('"')],
        ['Reference annotation','https://s3.amazonaws.com/macchiato.clue.io/builds/LINCS2020/geneinfo_beta.txt'],
        ['Archive','https://doi.org/10.5281/zenodo.8433206'],['SigCom endpoint',se['signature_url']],
        *[[q.split('/')[1],d] for q,d in inventory() if q.startswith('auxiliary/')],
        ['SigCom metadata digest',se['signature_sha']],['Selection plan digest',se['eligible_sha']],
        ['Original frame digest',se['alias_sha']],['Historical script digest',h['digests'][4]['sha256']],
        ['Historical ledger digest',h['digests'][0]['sha256']],['Historical repeated checks',h['digests'][1]['sha256']]])
    table('S34_inventory','local_layout sha256',inventory())
    table('S35_reconciliation','scope files profiles compared old_only',[
       ['Local controls',117,len(profiles),len(ok),0],
       ['Historical served',sum(bool(q.get('profiles')) for q in h['plates']),len(archived),len(archived),len(set(archived)-set(ok))],
       ['Present in both',len(set(z['url'] for z in src)&set(old1)),len(set(profiles)&set(archived)),len(overlaps),len((set(profiles)&set(archived))-set(overlaps))],
       ['Union with a served file',len({z['url'] for z in src if z['panel'] not in ('TR','TB')} | {z['url'] for z in h['plates'] if z.get('profiles')}),len(set(profiles)|set(archived)),len(set(ok)|set(archived)),len(set(archived)-set(ok))]])
    summary=dict(tables=meta,rows=sum(v1[0] for v1 in meta.values()),data_cells=sum(v1[0]*v1[1] for v1 in meta.values()),inputs=info['summary_digests'],tested=len(ok),
      absolute_mismatches=sum(t[6] for t in ok.values()),assessed_values=sum(t[3] for t in ok.values()),cross_panel=len(set(archived)|set(ok)),
      gene_positions=r['total_permuted'],symbol_positions=v['moved_symbols'],max_pearson_change=r['correlation_max_change'],catalogue=b['catalogue'],maximum_rounding=r['rounding_max'],
      interbuild_overlap=b['identical_positions'],localized_test=v['synthetic'])
    with (out/'checks.json').open('x',encoding='utf-8',newline='\n') as f:json.dump(summary,f,indent=2,sort_keys=True)
    print('Tables',len(meta),'records',summary['rows'],'cells',summary['data_cells'])
    return summary
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--out',type=Path,required=True)
    make(ap.parse_args().out)
