function [int_to_temp, cb] = get_colorbar_scale(frame_gray, fallback_int_to_temp)
% GET_COLORBAR_SCALE  Degrees C per gray level, read from the color bar that
% IRBIS burns into every AVI frame (see EQUATIONS.md section 1).
%
%   [int_to_temp, cb] = get_colorbar_scale(im2gray(frame), fallback)
%
% The AVI stores a gray picture: the bottom of the IRBIS display range is gray
% 0, the top is gray 255. So dT = (gray difference) x (range / 255), and the
% range must be read from the video, since it is whatever IRBIS was set to.
%
% How: the bar's gray falls linearly with row (fitted on the rows where it
% steps from one codec level to the next), and the tick marks give rows per
% degree. degC per gray = (degC per row) / (gray per row).
% Assumptions, both true for every recording checked so far (2026-11-17,
% 2026-11-19, 2026-12-03): ticks are TICK_STEP_C = 20 C apart, and the top of
% the range is TMAX_C = 145 C (only used for cb.Tmin, i.e. for the plate
% temperature written to the output, not for dT).
%
% The drawn bar reads about 1% wider than the range IRBIS was set to, and
% ranges are set in round numbers, so the span is rounded to the nearest 5 C.
%
% If the bar cannot be read (fewer than 3 evenly spaced ticks, too few gray
% steps, or an implausible range), a warning is printed and the fallback is
% returned with cb.ok = false.
%
% Layout (432 x 287 IRBIS frame): bar columns 387-428, labels in 399-417,
% ticks in columns 387-390 and 425-428.

TICK_STEP_C = 20;
TMAX_C = 145;
SPAN_ROUND_C = 5;
COL_BAR = 420;            % inside the bar, right of the labels
COL_TICK = [388 426];     % one column in each set of tick marks

cb = struct('ok', false, 'span', NaN, 'span_measured', NaN, 'Tmin', NaN, 'Tmax', TMAX_C, ...
    'gray_per_row', NaN, 'rows_per_tick', NaN, 'ticks', [], 'msg', '');
int_to_temp = fallback_int_to_temp;

try
    g = double(frame_gray);
    if size(g, 2) < max(COL_TICK)
        error('frame is %d px wide, color bar expected at columns 387-428', size(g, 2));
    end
    bar = g(:, COL_BAR);

    % tick rows: both tick columns differ from the bar by at least 8 codec levels
    d1 = abs(g(:, COL_TICK(1)) - bar); d2 = abs(g(:, COL_TICK(2)) - bar);
    isTick = d1 >= 64 & d2 >= 64;
    ticks = find(isTick);
    if numel(ticks) < 3, error('found %d tick marks', numel(ticks)); end
    ticks = ticks([true; diff(ticks) > 2]);          % one row per tick
    if numel(ticks) < 3, error('found %d tick marks', numel(ticks)); end
    sp = diff(ticks);
    if max(sp) - min(sp) > 2, error('uneven tick spacing %s', mat2str(sp')); end
    rows_per_tick = (ticks(end) - ticks(1)) / (numel(ticks) - 1);

    % gray per row: boundaries between adjacent codec levels (8 apart), away from ticks
    near_tick = imdilate(isTick, true(5, 1));
    r = (1:numel(bar) - 1)';
    step = abs(diff(bar)) == 8 & bar(1:end-1) > 0 & bar(2:end) > 0 & ...
        bar(1:end-1) < 248 & bar(2:end) < 248 & ~near_tick(1:end-1) & ~near_tick(2:end);
    if nnz(step) < 10, error('found %d gray steps in the bar', nnz(step)); end
    rb = r(step) + 0.5;                              % boundary row
    gb = max(bar(r(step)), bar(r(step) + 1));        % gray of the upper level at the boundary
    p = polyfit(rb, gb, 1);
    gray_per_row = abs(p(1));

    span_measured = 255 * (TICK_STEP_C / rows_per_tick) / gray_per_row;
    if span_measured < 60 || span_measured > 300, error('implausible display range of %.0f C', span_measured); end
    % IRBIS ranges are set in round numbers; the drawn bar reads ~1% wide
    % (131.6 C for the 15-145 C range), so round to the nearest SPAN_ROUND_C
    span = SPAN_ROUND_C * round(span_measured / SPAN_ROUND_C);
    int_to_temp = span / 255;

    cb.ok = true; cb.span = span; cb.span_measured = span_measured; cb.Tmin = TMAX_C - span;
    cb.gray_per_row = gray_per_row; cb.rows_per_tick = rows_per_tick; cb.ticks = ticks';
    cb.msg = sprintf('color bar: %.0f to %d C, %.4f C per gray level (measured span %.1f C; %d ticks, %.1f rows per %d C)', ...
        cb.Tmin, TMAX_C, int_to_temp, span_measured, numel(ticks), rows_per_tick, TICK_STEP_C);
catch err
    int_to_temp = fallback_int_to_temp;
    cb.msg = sprintf('could not read the color bar (%s); using %.4f C per gray level', err.message, fallback_int_to_temp);
    warning('get_colorbar_scale:fallback', '%s', cb.msg);
end
end
