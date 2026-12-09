function deid = get_deid_params()

deid.colorbar_image_indexes = [1 1 383 288];

deid.final_crop_indexes = [30 30 340 240];

% calibration constants (see EQUATIONS.md section 10)
% k: sets mass and SWE. 0.0022 from the 2026-12-03 bench drops (known volumes
% of water), with each video's color-bar step and a fitted plate temperature
% map (DEID_calibration/analysis/plate_gradient_fit.py). Physically
% k = kappa / (C_liq*T_p + L_v), but dT is in IRBIS display degrees, so k is a
% calibration constant. Was 0.003 until 2026-11-21, then 0.0026 until 2026-12-09.
deid.k_dLv = 0.0022;

% melting-speed density constant: sets particle volume, so snow and density
% (not SWE). 1.01e5 is the value of Singh et al. (2024), from melting lab ice,
% independent of k. An interim Alta station fit (7.6e4) was used from
% 2026-11-21 to 2026-12-09; with the bench k it is no longer needed.
deid.hf_rho_coeff = 1.01e05; % [K*s*m^-1]

end
