function [P, state] = overlap_track_frame(bw, state, t, opts)
%OVERLAP_TRACK_FRAME Assign every hydrometeor pixel of frame t to a particle.
%
% Droplets do not move on the plate, so a pixel belongs to whichever particle
% covered it in the previous frame. A pixel that was bare plate joins the
% particle it touches (the droplet spreading or flickering at its edge), except
% when a droplet older than opts.spread_frames gains at least opts.landing_frac
% of its area (and opts.landing_min_px pixels) at once: those pixels are a new
% flake landing on its edge and become a new particle. Blobs touching nothing
% are new particles. A particle that breaks into pieces keeps one id; two
% particles that touch keep their own pixels.
%
% Inputs:
%   bw    - logical hydrometeor mask of frame t
%   state - struct from the previous call (or [] for the first frame):
%           P (particle id per pixel), birth (frame each id appeared),
%           area (pixel count of each id in the previous frame), next_id
%   opts  - struct with spread_frames, landing_frac, landing_min_px
%
% Outputs:
%   P     - particle id per pixel (0 = background)

    if isempty(state)
        state = struct('P', zeros(size(bw)), 'birth', zeros(1024, 1), 'area', zeros(1024, 1), 'next_id', 0);
    end

    P = zeros(size(bw));
    inherit = bw & state.P > 0;
    P(inherit) = state.P(inherit);

    new_px = bw & ~inherit;
    if any(new_px(:))
        CC = bwconncomp(bw);
        for k = 1:CC.NumObjects
            pix = CC.PixelIdxList{k};
            np = pix(new_px(pix));
            if isempty(np)
                continue;
            end
            ip = pix(inherit(pix));
            if isempty(ip)
                [P, state] = new_particle(P, state, np, t); % landed on bare plate
                continue;
            end

            % owner of each new pixel = particle of the nearest inherited pixel in this blob
            [r, c] = ind2sub(size(bw), pix);
            r0 = min(r) - 1; c0 = min(c) - 1;
            box = false(max(r) - r0, max(c) - c0);
            [ri, ci] = ind2sub(size(bw), ip);
            box(sub2ind(size(box), ri - r0, ci - c0)) = true;
            [~, nearest] = bwdist(box);
            [rn, cn] = ind2sub(size(bw), np);
            [nr, nc] = ind2sub(size(box), nearest(sub2ind(size(box), rn - r0, cn - c0)));
            owner = reshape(P(sub2ind(size(bw), nr(:) + r0, nc(:) + c0)), [], 1); % column even for one-row blobs

            for q = unique(owner)'
                g = np(owner == q);
                grew = numel(g) >= max(opts.landing_min_px, opts.landing_frac * state.area(q));
                if t - state.birth(q) > opts.spread_frames && grew
                    [P, state] = new_particle(P, state, g, t); % a new flake on the edge of q
                else
                    P(g) = q; % q spreading, or edge flicker
                end
            end
        end
    end

    % areas this frame, for the next frame's landing test
    ids = P(P > 0);
    if ~isempty(ids)
        counts = accumarray(ids, 1, [state.next_id 1]);
        present = counts > 0;
        state.area(present) = counts(present);
    end
    state.P = P;
end

function [P, state] = new_particle(P, state, pix, t)
    state.next_id = state.next_id + 1;
    id = state.next_id;
    if id > numel(state.birth)
        state.birth(2 * id) = 0;
        state.area(2 * id) = 0;
    end
    state.birth(id) = t;
    P(pix) = id;
end
