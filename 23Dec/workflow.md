<img width="193" height="465" alt="image" src="https://github.com/user-attachments/assets/cac98247-dbcd-48d2-8362-6af31e4db77e" />Add more features like delete past runs, etc. Give it a professional look, can make it more better
Ranking all variants is wrong I think so because critic-topsis method doesn't need weights file rather it computes weights from the data as given in script.
Plots should also be there in output.
No redundant files should be there in output like scores_all.csv (scores_all.xlsx is fine), similarly for selected_variants
There should be Resume option if in case user mistakenly clicks on Stop button.
Rather than having sentences in app, we can make more user or colleagues friendly in terms of tabs, interface, etc.
Check for all the possible test cases, all the bug fixes, any missing thing etc., any improvements, etc. etc. since it will be used by company.
I think we should upload codon.csv, tgcn.csv for CHO, human, E.coli; rest user can upload, or rely on user only?
Ranking should happen first on whole data I mean on scores output to pick top 1/Rank 1. 
After ranking, selection will happen based on cohorts/criterias (Best_CAI & others) & then these will be ranked.
Since, weights are same for both MFE & dG_40nt metrics, so keep only MFE mertric in weights & plots




(base) [yashba@spsygngs00004 DNA_Chisel]$ file codon_pipeline_updated.zip
codon_pipeline_updated.zip: HTML document, ASCII text, with very long lines
(base) [yashba@spsygngs00004 DNA_Chisel]$ dir "C:\Users\YASHBA\Downloads\codon_pipeline_updated.zip"
dir: cannot access C\:\\Users\\YASHBA\\Downloads\\codon_pipeline_updated.zip: No such file or directory




Metric	Weight
CAI	0.062966
tAI	0.057923
minmax_mean	0.043154
GC_pct	0.04349
GC_max_60bp	0.050598
GC3_pct	0.044027
CpG_density_per100bp	0.065708
TIS_accessibility_5p	0.101427
win_unpaired_5p_pct	0.140283
MFE_min_window	0.073867
stable_structure_count	0.053542
repeat_count_10bp	0.062935
tm_5p_30nt	0.079044
win_worst_40nt_dG	0.073867
win_hairpins_below_cutoff	0.04717



