# VERIFIED_FOLLOWUP_ABC_V1
from common.verified_followup import draw_paired, draw_proportions
stats_b=draw_paired(followup_obs_model, SESSION, FIGDIR, 'Sup10B_HbA1c_only_Holm')
stats_c=draw_proportions(followup_obs_model, SESSION, FIGDIR, 'Sup10C_HbA1c_only_proportions')
