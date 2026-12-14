from pathlib import Path
import pandas as pd
O=Path('outputs/extended-measurement-pilot')
rows=[
('joint_U2V','Joint chemistry','mean_x(U^2 V)','retrospective','Requires calibrated co-registered U,V; block averaging changes the joint moment'),
('joint_covUV','Joint chemistry','mean_x(UV)-mean_x(U)*mean_x(V)','retrospective','Not a correlation coefficient; retains amplitude'),
('joint_covU2V','Joint chemistry','mean_x(U^2 V)-mean_x(U^2)*mean_x(V)','retrospective','Not independent of the other moments'),
('dynamic_U_slope','Dynamics','(mean U at120.05 - mean U at120)/0.05','continuation','Finite difference; detector noise amplified'),
('dynamic_V_slope','Dynamics','(mean V at120.05 - mean V at120)/0.05','continuation','Finite difference; detector noise amplified'),
('dynamic_field_change1','Dynamics','RMS across both species and space of F121-F120','continuation','Includes realization-specific rearrangement'),
('activity_mean','Activity','mean_x(r), r=k U^2 V; imperfect sensor instead reads r/(1+r)','virtual reporter','At steady state ideal total activity is supply constrained'),
('activity_cv','Activity','SD_x(signal)/mean_x(signal)','virtual reporter','Ideal signal r; imperfect signal saturated and noisy'),
('activity_lag_change1','Activity','Bulk reporter at121 minus initial reporter; tau=0.5','virtual reporter','Initialized in equilibrium; interval-integrated approximation, passive/no feedback'),
('pulse_V_depletion05','Pulse','[delivered delta V - (mean Vpulse120.05-mean Vcontrol120.05)]/0.05','paired pulse/control','Delivered dose known exactly; measurements can have calibration error'),
('pulse_U_response1','Pulse','mean Upulse121 - mean Ucontrol121','paired pulse/control','Raw response; dose scales with initial mean V'),
('pulse_field_response1','Pulse','RMS of Fpulse121-Fcontrol121','paired pulse/control','Raw response includes dose and chemical scales'),
('pulse_field_response5','Pulse','RMS of Fpulse125-Fcontrol125','paired pulse/control','Residual response, not a measured recovery time'),
('control_V_depletion05','Matched control','-[mean V120.05-mean V120]/0.05','continuation','Sign reversal of dynamic_V_slope'),
('control_U_change1','Matched control','mean U121-mean U120','continuation','Same endpoint as pulse_U_response1'),
('control_field_change1','Matched control','RMS of F121-F120','continuation','Duplicate of dynamic_field_change1, retained in control panel'),
('control_field_change5','Matched control','RMS of F125-F120','continuation','Same endpoint as pulse_field_response5'),
('k_balance','Mechanistic benchmark','b/mean_x(U^2 V)','derived','Assumes steady state and calibrated joint concentrations'),
('k_dynamic','Mechanistic benchmark','(b-d(mean V)/dt)/mean_x(U^2 V)','derived','Derivative approximated over 0.05'),
('k_pulse','Mechanistic benchmark','pulse_V_depletion05/[delta V * mean_x(U120^2)]','derived','Initial-slope approximation, not exact at finite interval'),
('standardized_assay','Positive control','Reaction rate at U=1,V=1: k; imperfect assay has 5% lognormal error','clamped assay','Assumes model k preserved outside tissue; direct benchmark')]
pd.DataFrame(rows,columns=['measurement','family','definition','implementation','limitation']).to_csv(O/'measurement_catalog.csv',index=False)
