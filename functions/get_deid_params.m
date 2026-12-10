function deid = get_deid_params()

% image regions (imcrop [xmin ymin width height]). Since 2026-12-10 both are
% found per video by get_plate_geometry.m, which locates the Kapton tape:
%   plate temperature = brightest pixel on the tape (not anywhere on the plate)
%   analysis crop     = columns 1..plate_x_max, all rows but tape_rows on the tape's side
% The color bar starts at x = 385. The tape is at most 25 rows deep (2026-11 and -12 recordings).
deid.plate_x_max = 380;
deid.tape_rows = 30;
deid.tape_min_px = 100;   % the smallest tape seen: 170 px (2026-11-19, mostly out of frame)

% fallbacks, used only if get_plate_geometry finds no tape (the regions used until 2026-12-10)
deid.colorbar_image_indexes = [1 1 383 288];   % brightest pixel anywhere left of the color bar
deid.final_crop_indexes = [30 30 340 240];

% calibration constants (see EQUATIONS.md section 10)
% k: sets mass and SWE. 0.0018 from the 2026-12-03 bench drops in the current
% camera view (5, 10, 20 uL _000 videos, 25 drops): median per-drop k, with
% each video's color-bar step, the tape-only plate reading and no plate map
% (a plate map centered on the Kapton gives the same value).
% DEID_calibration/analysis/k_calibration_000.py. Physically
% k = kappa / (C_liq*T_p + L_v), but dT is in IRBIS display degrees, so k is a
% calibration constant. Was 0.003 until 2026-11-21, 0.0026 until 2026-12-09,
% 0.0022 (with a fitted plate map) until 2026-12-10.
deid.k_dLv = 0.0018;

% melting-speed density constant: sets particle volume, so snow and density
% (not SWE). INTERIM 8e4 (2026-12-10), chosen to bring storm density to about
% 85 kg/m^3 with k = 0.0018, until a direct density measurement replaces it.
% The paper's 1.01e5 (Singh et al. 2024) comes from its own processing, which
% the paper's equations as written do not reproduce (EQUATIONS.md section 10).
% Was 1.01e5, then 7.6e4 (station fit, 2026-11-21 to 12-09), then 1.01e5.
deid.hf_rho_coeff = 8e04; % [K*s*m^-1]

end
