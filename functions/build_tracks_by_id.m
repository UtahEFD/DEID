function [dT_fbf, perimeter_fbf, area_fbf, rectArea_fbf, majorAxis_fbf, max_h_obs] = ...
    build_tracks_by_id(h_data_cells, num_frames)
%BUILD_TRACKS_BY_ID Arrange overlap-tracked particles into the row-per-track
% matrices that pbp_method expects (same outputs as sort_h_data_cells).
%
% Each particle id (column 8 of h_data_cells) gets one row for its whole life.
% A row is reused by a later particle only after it has been empty for at least
% one frame, so pbp_method's split into unbroken runs gives one particle per run.

    has_data = ~cellfun(@isempty, h_data_cells);
    if ~any(has_data)
        [dT_fbf, perimeter_fbf, area_fbf, rectArea_fbf, majorAxis_fbf] = deal([]);
        max_h_obs = [];
        return;
    end

    max_id = max(cellfun(@(x) max([x(:, 8); 0]), h_data_cells(has_data)));
    row_of = zeros(max_id, 1);
    last_frame = zeros(0, 1);
    for t = find(has_data)'
        ids = h_data_cells{t}(:, 8);
        for id = ids(row_of(ids) == 0)'
            row = find(last_frame < t - 1, 1);
            if isempty(row)
                row = numel(last_frame) + 1;
            end
            row_of(id) = row;
            last_frame(row) = t;   % mark the row taken, so the next new particle in this frame gets another row (fix 2026-12-21)
        end
        last_frame(row_of(ids)) = t;
    end

    max_h_obs = numel(last_frame);
    [dT_fbf, perimeter_fbf, area_fbf, rectArea_fbf, majorAxis_fbf] = deal(zeros(max_h_obs, num_frames));
    for t = find(has_data)'
        d = h_data_cells{t};
        rows = row_of(d(:, 8));
        % columns: [centroid x, centroid y, dT, perimeter, area, rect area, major axis, id]
        dT_fbf(rows, t) = d(:, 3);
        perimeter_fbf(rows, t) = d(:, 4);
        area_fbf(rows, t) = d(:, 5);
        rectArea_fbf(rows, t) = d(:, 6);
        majorAxis_fbf(rows, t) = d(:, 7);
    end
end
