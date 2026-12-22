from core import *
for src,key in [('Table_S5_','reference_panel'),('Table_S12_','HHQ'),('Weight_thresholds','thresholds'),('Reference_counts','controls'),('Gamma_dropouts','omissions'),('Beta_member_review','member_review')]:
 d=protein(src)
 save(d.loc[:,~d.columns.str.contains('matched|neighbour')],'S12_'+key+'.tsv')
save(protein('References'),'S7_reference_tips.tsv')
save(protein('Table_S10_'),'S6_occurrences.tsv.gz')
