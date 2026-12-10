function [pbp_table, pbp_table_filtered, avi_summary_table, time_series_fbf] = process_one_video( ...
    filename, working_dir, colorbar_image_indexes,...
    final_crop_indexes, ...
    min_thres, minimum_hydro_area, sort_threshold, areaTol, ...
    SWEfactor_threshold, evapTime_min, evapTime_max, dT_min, ...
    mPerPix, m2PerPix2, int_to_temp_conversion, ...
    k_dLv, hf_rho_coeff, rho_water, rho_ice, sigma_ice, mmPerM, track_opts)

% PROCESS_ONE_VIDEO Process one AVI file end-to-end.
% track_opts (optional): struct with field tracker = 'centroid' (default) or
% 'overlap', plus spread_frames, landing_frac, landing_min_px (get_thresholds).

if nargin < 22
    track_opts = struct('tracker', 'centroid');
end

full_filename = fullfile(working_dir, filename);
vid = VideoReader(full_filename);

% define a stable cropped image for sizes (and optional intensity
% fallback):

tmp = readFrame(vid);
tmpg = im2gray(tmp);

% find the Kapton tape: the plate temperature is read from the tape only, and
% the analysis crop is the whole plate except the tape's rows. The rectangles
% passed in are only the fallback (get_plate_geometry.m)
geo = get_plate_geometry(VideoReader(full_filename), colorbar_image_indexes, final_crop_indexes);
fprintf('%s: %s\n', filename, geo.msg);
colorbar_image_indexes = geo.kapton_rect;   % fbf_method takes the plate temperature from this region
final_crop_indexes = geo.crop_rect;
frame_cropped_ref = imcrop(tmpg, final_crop_indexes);

% degrees C per gray level, read from the color bar burned into this video
% (int_to_temp_conversion from get_physical_constants is only the fallback)
[int_to_temp_conversion, cbar] = get_colorbar_scale(tmpg, int_to_temp_conversion);
fprintf('%s: %s\n', filename, cbar.msg);

% restart reader so you can read from the beginning again:

vid = VideoReader(full_filename);

% get metaData for video processing:

vid_dir = dir(full_filename);
vid_fps = vid.FrameRate;
num_frames = vid.NumFrames;

% construct time series:

vid_end_time = datetime([vid_dir.date]);
time_series = datetime(vid_end_time - (0:num_frames) * seconds(1/vid_fps), 'Format', 'dd-MMM-yyyy HH:mm:ss.SSS');
time_series = flip(time_series);

% CALL fbf_method.m and run frame-by-frame method: this outputs SWE_fbf

[SWE_fbf, time_series_fbf, h_data_cells, hp_area, h_mass_fbf_min, plate_temp] = fbf_method( ...
    vid, num_frames, frame_cropped_ref, final_crop_indexes, ...
    min_thres, minimum_hydro_area, mPerPix, m2PerPix2, ...
    int_to_temp_conversion, colorbar_image_indexes, k_dLv, vid_fps, time_series, track_opts);
if cbar.ok
    plate_temp = plate_temp + cbar.Tmin;   % gray 0 is the bottom of the display range, not 0 C
end

% Arrange particles into one row per track: overlap tracking already labeled
% them; otherwise sort_h_data_cells.m matches blobs by centroid (sortPositions_v2.m)

if strcmp(track_opts.tracker, 'overlap')
    [dT_fbf, perimeter_fbf, area_fbf, rectArea_fbf, majorAxis_fbf, max_h_obs] = ...
        build_tracks_by_id(h_data_cells, num_frames);
else
    [dT_fbf, perimeter_fbf, area_fbf, rectArea_fbf, majorAxis_fbf, ~, max_h_obs] = ...
        sort_h_data_cells(h_data_cells, num_frames, sort_threshold, filename);
end

% no hydrometeors: still build a zeroed summary row (with hot plate area) so
% callers can write DEID_aviTotals.csv and update the storm files
if isempty(max_h_obs)
    [pbp_table, avi_summary_table, pbp_table_filtered] = append_gap_row_and_summary( ...
        timetable(), hp_area, rho_water, rho_ice, sigma_ice, h_mass_fbf_min, evapTime_min, evapTime_max, dT_min, plate_temp);
    time_series_fbf = NaT(1,0);
    return;
end

% CALL pbp_method.m and run particle by particle method:

pbp_table = pbp_method( ...
    dT_fbf, perimeter_fbf, area_fbf, rectArea_fbf, majorAxis_fbf, max_h_obs, ...
    areaTol, k_dLv, vid_fps, time_series, hp_area, mmPerM, SWE_fbf, ...
    SWEfactor_threshold, hf_rho_coeff, rho_water, rho_ice, sigma_ice);

% FILTER data: call append_gap_row_and_summary for filtered pbp data
% append_gap_row_and_summary will call build_avi_summary_table.m

[pbp_table, avi_summary_table, pbp_table_filtered] = append_gap_row_and_summary( ...
    pbp_table, hp_area, rho_water, rho_ice, sigma_ice, h_mass_fbf_min, evapTime_min, evapTime_max, dT_min, plate_temp);
end
