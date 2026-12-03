# Sup5F: medication prevalence bars; same output is called by Response1-2.
from common.medication_panels import draw_F
candidate=SESSION.output/'reviewer_runs/responses/1-2/tables/Reviewer1_2_medication_prevalence_by_phenotype.csv'
draw_F(qobs, OUTDIR, reviewer_table=candidate if candidate.is_file() else None)
