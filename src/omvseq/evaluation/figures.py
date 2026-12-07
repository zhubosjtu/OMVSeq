"""Python-only figures from audited data and locked outer predictions."""
import json,pathlib
import numpy as np,pandas as pd

BASELINES=['B0_random','B1_physchem_linear','B2_physchem_tree','B3_homology','B4_localization_proxy']
def make_figures(root,audit,metrics,predictions):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    root=pathlib.Path(root); folder=root/'reports/figures'; folder.mkdir(parents=True,exist_ok=True)
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':7,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.8,'svg.fonttype':'none','pdf.fonttype':42,'legend.frameon':False})
    evidence=pd.read_parquet(root/'data/curated/evidence.parquet'); samples=pd.read_parquet(root/'data/curated/samples.parquet'); data=evidence.merge(samples[['sample_id','study_id']],on='sample_id',validate='many_to_one')
    counts=data.loc[data.quality_tier.isin(['A','B'])].groupby(['study_id','quality_tier']).sequence_sha256.nunique().unstack(fill_value=0).reindex(columns=['A','B'],fill_value=0); rows=data.groupby(['study_id','quality_tier']).size().unstack(fill_value=0).reindex(columns=['A','B','Q','X'],fill_value=0)
    counts.to_csv(folder/'source_evidence_counts.tsv',sep='\t'); rows.to_csv(folder/'parser_row_counts.tsv',sep='\t'); metrics.to_csv(folder/'outer_metrics_source.tsv',sep='\t',index=False); paths=[]
    def save(fig,name):
        fig.canvas.draw(); renderer=fig.canvas.get_renderer()
        for ax in fig.axes:
            for text in ax.texts+[ax.title,ax.xaxis.label,ax.yaxis.label]:
                if text.get_text() and not np.isfinite(text.get_window_extent(renderer).bounds).all(): raise RuntimeError('Invalid figure geometry')
        for suffix in ['svg','pdf','png']:
            p=folder/f'{name}.{suffix}'; fig.savefig(p,dpi=300,bbox_inches='tight'); paths.append(str(p.relative_to(root)))
        plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(180/25.4,65/25.4),layout='constrained'); x=np.arange(len(counts)); axes[0].bar(x-.17,counts.A,.34,color='#DE8F56',label='A evidence'); axes[0].bar(x+.17,counts.B,.34,color='#6299BC',label='B evidence'); axes[0].set_xticks(x,counts.index); axes[0].set_ylabel('Unique mapped sequences'); axes[0].set_title('a  Public evidence',loc='left',fontweight='bold'); axes[0].legend(fontsize=7); axes[0].text(.98,.98,f"A = {audit['A_positives']:,} unique",transform=axes[0].transAxes,ha='right',va='top',fontsize=7)
    bottom=np.zeros(len(rows)); colors={'A':'#DE8F56','B':'#6299BC','Q':'#B9BDC1','X':'#E3E3E3'}
    for col in ['A','B','Q','X']:
        axes[1].bar(np.arange(len(rows)),rows[col],bottom=bottom,color=colors[col],label=col); bottom+=rows[col].to_numpy()
    axes[1].set_xticks(np.arange(len(rows)),rows.index); axes[1].set_ylabel('Parsed evidence rows'); axes[1].set_title('b  Mapping / evidence audit',loc='left',fontweight='bold'); axes[1].legend(ncol=4,fontsize=7,loc='upper center',bbox_to_anchor=(.5,-.12)); save(fig,'public_evidence_audit')
    def comparison_grid(selected,name,title,benches=None):
        benches=benches or ['H','S','G']
        fig,axes=plt.subplots(1,len(benches),figsize=(180/25.4,85/25.4),layout='constrained',sharey=True)
        per_ref=metrics.loc[metrics.model.isin(selected)].groupby(['benchmark','reference_id','model'],as_index=False).EF_known.mean() if len(metrics) else pd.DataFrame()
        references=sorted(per_ref.reference_id.unique()) if len(per_ref) else []; colors=['#0072B2','#D55E00','#009E73']; offsets=np.linspace(-.13,.13,len(references))
        labels={'Ablation_unweighted':'Unweighted','Ablation_U_ratio_1':'U:P 1','Ablation_U_ratio_10':'U:P 10','Ablation_one_PU_bag':'1 bag','Ablation_remove_largest_study':'Drop study','Ablation_remove_largest_family':'Drop family','Selected_workflow':'Selected','Selected_CPU_baseline':'CPU','Selected_PLM_workflow':'PLM','M1_PLM_global_linear':'M1','M2_PLM_terminal_physchem_PU':'M2','Ablation_M2_terminals_only':'Terminals only','Ablation_M2_no_global':'No global','Ablation_M2_no_physchem':'No physchem','Ablation_M2_no_terminals':'No terminals','Ablation_M2_global_only':'Global only','Ablation_A_plus_B':'A+B'}
        if len(per_ref): per_ref.to_csv(folder/(name+'_source.tsv'),sep='\t',index=False)
        for ax,bench,letter in zip(axes,benches,'abcd'):
            for j,model in enumerate(selected):
                subset=per_ref.loc[per_ref.benchmark.eq(bench)&per_ref.model.eq(model)] if len(per_ref) else pd.DataFrame()
                for k,reference in enumerate(references):
                    value=subset.loc[subset.reference_id.eq(reference),'EF_known']
                    label='S01: Bacteroides' if reference.startswith('S01') else 'S08: Xanthomonas' if reference.startswith('S08') else 'S06: Pst' if reference.startswith('Pst') else 'S09: Aeromonas' if reference.startswith('S09') else 'S10: Pectobacterium' if reference.startswith('S10') else reference
                    if len(value): ax.scatter(j+offsets[k],float(value.iloc[0]),s=14,color=colors[k%len(colors)],alpha=.85,label=label if j==0 and bench=='H' else None)
                if len(subset): ax.scatter(j,float(subset.EF_known.mean()),marker='_',s=90,color='#333333')
                else: ax.text(j,.5,'NA',ha='center',fontsize=7,rotation=90)
            ax.axhline(1,color='#888888',ls='--',lw=.8); ax.set_xticks(np.arange(len(selected)),[m.split('_')[0] if m in BASELINES else labels.get(m,m) for m in selected],rotation=60,ha='right',fontsize=7); ax.set_title(letter+'  '+bench,loc='left',fontweight='bold')
        handles,legend_labels=axes[0].get_legend_handles_labels()
        if handles: fig.legend(handles,legend_labels,loc='outside upper center',ncol=3,fontsize=7)
        axes[0].set_ylabel('EF_known at top 5%'); fig.supxlabel(title,fontsize=7); save(fig,name)
    primary=bool(audit['initial_scientific_gate_passed']);scope='Primary A evidence' if primary else 'Exploratory A+B evidence'
    selected=['Selected_workflow'] if primary else ['Selected_CPU_workflow']
    comparison_grid(BASELINES+(['M1_PLM_global_linear','M2_PLM_terminal_physchem_PU'] if primary else [])+selected,'sequence_baselines_HSG',scope+'; black line: reference mean')
    if len(metrics):
        pu=['M2_PLM_terminal_physchem_PU' if primary else 'B1_physchem_linear']+[m for m in ['Ablation_one_PU_bag','Ablation_unweighted','Ablation_U_ratio_1','Ablation_U_ratio_10','Ablation_remove_largest_study','Ablation_remove_largest_family'] if m in set(metrics.model)]
        comparison_grid(pu,'pu_ablations_HSG',scope+'; P/U and source/family sensitivities')
        if primary:
            architecture=['M1_PLM_global_linear','Ablation_M2_global_only','Ablation_M2_terminals_only','Ablation_M2_no_physchem','M2_PLM_terminal_physchem_PU']
            comparison_grid(architecture,'plm_architecture_HSG','Frozen global/terminal/fusion representations; C inherited for ablations')
            comparison_grid(['M2_PLM_terminal_physchem_PU','Ablation_M2_no_physchem','Ablation_M2_no_terminals','Ablation_M2_no_global','Ablation_A_plus_B'],'plm_fusion_sensitivity_HSG','Frozen PLM feature contributions and A+B training; same A test backgrounds')
            comparison_grid(BASELINES+['M1_PLM_global_linear','M2_PLM_terminal_physchem_PU','Selected_workflow'],'homology_threshold_sensitivity','Homology identity sensitivity; bidirectional coverage at least 80%',['H','H50'])
    seq=pd.read_parquet(root/'data/curated/sequences.parquet'); fig,ax=plt.subplots(figsize=(90/25.4,60/25.4),layout='constrained'); ax.hist(seq.length,bins=np.geomspace(max(1,seq.length.min()),seq.length.max()+1,45),color='#92ADBA',edgecolor='white',lw=.3); ax.set_xscale('log'); ax.set_xlabel('Sequence length (aa)'); ax.set_ylabel('Unique sequences'); ax.set_title('Audited sequence lengths',loc='left',fontweight='bold'); save(fig,'reference_length_coverage')
    stratpath=root/'reports/stratified_public_metrics.parquet'
    if stratpath.exists():
        strat=pd.read_parquet(stratpath); strat=strat.loc[strat.model.eq('Selected_workflow' if primary else 'B1_physchem_linear') & strat.status.eq('COMPLETE')]; strat.to_csv(folder/'stratification_source.tsv',sep='\t',index=False)
        fig,axes=plt.subplots(2,3,figsize=(180/25.4,115/25.4),layout='constrained',sharey=True)
        for row,kind in enumerate(['length_bin','nearest_returned_similarity_bin']):
            for col,bench in enumerate(['H','S','G']):
                ax=axes[row,col]; subset=strat.loc[strat.benchmark.eq(bench) & strat.stratum_kind.eq(kind)]
                if len(subset):
                    perref=subset.groupby(['reference_id','stratum']).Recall_known_stratum_same_full_ranking.mean().unstack(0); order=sorted(perref.index,key=lambda x:int(x)) if kind=='length_bin' else [x for x in ['NO_RETURNED_HIT','<0.30','0.30–0.50','>=0.50'] if x in perref.index]; perref=perref.reindex(order); xx=np.arange(len(order)); ax.plot(xx,perref.mean(axis=1),color='#356889',marker='o',ms=3,lw=1)
                    ax.set_xticks(xx,[x.replace('NO_RETURNED_HIT','No returned hit') for x in order] if row else order,rotation=45 if row else 0,ha='right' if row else 'center',fontsize=7)
                else: ax.text(.5,.5,'Unavailable',transform=ax.transAxes,ha='center')
                ax.set_ylim(0,1); ax.set_title(bench if row==0 else 'Similarity strata',loc='left',fontweight='bold'); ax.set_xlabel('Train-defined length bin' if row==0 else 'Nearest returned weighted identity',fontsize=7)
        fig.supylabel('Known-positive recall in full-panel top 5%',fontsize=7); fig.suptitle('Selected workflow: reference-weighted descriptive strata' if primary else 'B1 strata: exploratory reference-weighted means',fontsize=8); save(fig,'length_similarity_strata')
    family_path=root/'reports/family_concentration.json'
    if family_path.exists():
        family=json.loads(family_path.read_text()); counts=pd.Series(family['top_families']).iloc[:10]; counts.rename_axis('homology_group').to_csv(folder/'largest_positive_families.tsv',sep='\t',header=['unique_positive_sequences']); fig,ax=plt.subplots(figsize=(90/25.4,65/25.4),layout='constrained'); ax.barh(np.arange(len(counts)),counts.to_numpy(),color='#92ADBA'); ax.set_yticks(np.arange(len(counts)),['F'+str(i+1) for i in range(len(counts))]); ax.invert_yaxis(); ax.set_xlabel('Unique known-positive sequences'); ax.set_title('Largest positive homology groups',loc='left',fontweight='bold'); save(fig,'family_concentration')
    status={'backend':'Python/matplotlib','generated_figures':paths,'actual_data_only':True,'interval_note':'Points are reference-level descriptive values; mean markers are not cross-study confidence intervals. H fold fragments are averaged within reference first.','primary_evidence_status':'A-tier gate unmet' if not audit['initial_scientific_gate_passed'] else 'eligible','unavailable_panels':['PLM global/terminal/fusion','A-only primary evaluation'] if not audit['initial_scientific_gate_passed'] else [],'source_data':[p.name for p in folder.glob('*.tsv')]}; (folder/'figure_qa.json').write_text(json.dumps(status,indent=2)); return paths
