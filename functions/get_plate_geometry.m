function geo = get_plate_geometry(vid, fallback_kapton_rect, fallback_crop_rect)
% GET_PLATE_GEOMETRY  Find the Kapton tape in this video and set the two image regions.
%
%   geo = get_plate_geometry(vid, fallback_kapton_rect, fallback_crop_rect)
%
% The tape and the camera have moved between recordings (tape at the bottom
% of the frame for the 2026-11 storms, at the top since 2026-12-03, and
% shifted sideways between storms), so the regions are found per video
% instead of being fixed.
%
% Tape: the largest bright region touching the top or bottom edge of the
% plate (left of the color bar), found in the per-pixel minimum of a few
% frames spread over the video, so that drops, flakes or a hand that come
% and go are removed and the fixed tape stays.
%
% Returns imcrop rectangles [xmin ymin width height]:
%   geo.kapton_rect  the tape plus 2 px: the plate temperature is the
%                    brightest pixel in here (was: anywhere left of the bar)
%   geo.crop_rect    the analysis area: plate columns 1..plate_x_max, all
%                    rows except deid.tape_rows rows on the tape's side. The
%                    same size for every video with the tape on either side,
%                    so the hot-plate area is constant within a storm.
%   geo.side         'top' or 'bottom' (where the tape is)
%   geo.ok, geo.msg  false + the fallback rectangles if no tape was found
%
% See EQUATIONS.md section 1.

deid = get_deid_params();
geo = struct('kapton_rect', fallback_kapton_rect, 'crop_rect', fallback_crop_rect, ...
    'side', '', 'tape_bbox', [], 'ok', false, 'msg', '');

n = vid.NumFrames;
idx = unique(round(linspace(1, max(1, n - 5), min(10, max(1, n - 5)))));
g = im2gray(read(vid, idx(1)));
for i = idx(2:end)
    g = min(g, im2gray(read(vid, i)));
end
[H, W] = size(g);
xmax = min(deid.plate_x_max, W);
L = g(:, 1:xmax);

top = max(L(:));
cc = bwconncomp(L >= double(top) - 16);   % within two codec steps of the brightest
best = 0; npx = 0;
for j = 1:cc.NumObjects
    [y, ~] = ind2sub(size(L), cc.PixelIdxList{j});
    touches = any(y == 1) || any(y == H);
    if touches && numel(y) > npx, best = j; npx = numel(y); end
end

if best == 0 || npx < deid.tape_min_px
    geo.msg = sprintf(['WARNING: Kapton tape not found (no bright region of >= %d px at the top or ' ...
        'bottom edge); using the fixed fallback regions'], deid.tape_min_px);
    warning('%s', geo.msg);
    return;
end

[y, x] = ind2sub(size(L), cc.PixelIdxList{best});
x1 = max(min(x) - 2, 1); x2 = min(max(x) + 2, xmax);
y1 = max(min(y) - 2, 1); y2 = min(max(y) + 2, H);
geo.tape_bbox = [min(x) max(x) min(y) max(y)];
geo.kapton_rect = [x1, y1, x2 - x1, y2 - y1];

if any(y == 1) && ~any(y == H)
    geo.side = 'top';
    ext = max(y);
    geo.crop_rect = [1, deid.tape_rows + 1, xmax - 1, H - deid.tape_rows - 1];
else
    geo.side = 'bottom';
    ext = H - min(y) + 1;
    geo.crop_rect = [1, 1, xmax - 1, H - deid.tape_rows - 1];
end

geo.ok = true;
geo.msg = sprintf('Kapton at the %s, x %d-%d, y %d-%d (gray %d); analysis crop x 1-%d, y %d-%d', ...
    geo.side, min(x), max(x), min(y), max(y), top, xmax, geo.crop_rect(2), geo.crop_rect(2) + geo.crop_rect(4));
if ext + 3 > deid.tape_rows
    geo.ok = false;
    geo.msg = [geo.msg sprintf(' -- WARNING: the tape reaches %d rows in, past the %d rows cut off; check the frame', ext, deid.tape_rows)];
    warning('%s', geo.msg);
end
end
