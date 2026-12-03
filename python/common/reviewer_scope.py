VERSION='CMC_MINIMAL_MEDICATION_V4'
def scope_for(key):
    if key in ['Response01_04','Response06_03']:return 'Reviewer-specific medication sensitivity: original Models 1/2/3 and drug-naive analysis retained'
    if key.startswith('Response03_04'):return 'Statin-LDL reviewer sensitivity retained'
    if key in ['Response04_11','Sup08','TableS11']:return 'Original clinical/medication plus glycemic-coupling sensitivity retained'
    if key.startswith('Fig07') or key.startswith('Sup10'):return 'Existing CREDO-K longitudinal/remission methods unchanged'
    if key in ['Response04_10','Fig04EFG','Sup06ABC']:return 'Age/Sex/BMI-adjusted models; no medication adjustment; raw scatter retained'
    return 'Patched CMC inference: Age/Sex/BMI; body composition Age/Sex only; no general medication adjustment. Descriptive maps and unrelated methods unchanged.'
