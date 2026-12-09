function thresh = get_thresholds()

thresh.min_thres = 70;
thresh.minimum_hydro_area = 2;
thresh.sort_threshold = 20;

% particle tracking: 'centroid' (sortPositions_v2, blobs within sort_threshold px)
% or 'overlap' (pixels inherit the particle that covered them the frame before)
thresh.tracker = 'overlap';  % 2026-11-19: centroid chained flakes on a crowded plate (snow x2.5)
thresh.spread_frames = 2;    % overlap: a droplet may still spread this many frames after landing
thresh.landing_frac = 0.25;  % overlap: later growth of >= this fraction of its area is a new flake...
thresh.landing_min_px = 4;   % ...and at least this many pixels

% residue: pixels above min_thres in at least this fraction of a video's frames
% are residue (Singh et al. 2021, App. B); [] turns the correction off
thresh.residue_frac = 0.9;
thresh.minimum_drop_life = 0;

thresh.areaTol = 0;
thresh.SWEfactor_threshold = 2;

thresh.evapTime_min = 1/15;
thresh.evapTime_max = 30; % 10 s while the centroid tracker chained flakes; with the overlap tracker 10-30 s droplets are real (~30% of mass in heavy snow)

thresh.dT_min = 5;

thresh.noiseThresh = 999;

end