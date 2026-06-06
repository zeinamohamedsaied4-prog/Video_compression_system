function video = generate_test_video(type, num_frames, H, W)
% GENERATE_TEST_VIDEO  Creates synthetic grayscale video sequences
%
%  Inputs:
%    type       - 'moving_square' | 'bouncing_circle' | 'static' |
%                 'checkerboard' | 'random_noise'
%    num_frames - number of frames
%    H, W       - frame height and width
%
%  Output:
%    video      - H x W x num_frames uint8 array

video = zeros(H, W, num_frames, 'uint8');

switch lower(type)

    case 'moving_square'
        % A white square moving horizontally on a dark background
        sq_size = round(min(H,W) / 4);
        for f = 1:num_frames
            frame = zeros(H, W);
            % Square moves from left to right
            x_start = round(1 + (W - sq_size - 1) * (f-1) / max(num_frames-1,1));
            y_start = round((H - sq_size) / 2);
            x_end = min(x_start + sq_size - 1, W);
            y_end = min(y_start + sq_size - 1, H);
            frame(y_start:y_end, x_start:x_end) = 220;
            video(:,:,f) = uint8(frame);
        end

    case 'bouncing_circle'
        % A circle bouncing diagonally
        radius = round(min(H,W) / 6);
        cx = radius + 1; cy = radius + 1;
        dx = 2; dy = 2;
        for f = 1:num_frames
            frame = uint8(30 * ones(H, W));  
            % Draw filled circle
            for r = max(1, cy-radius):min(H, cy+radius)
                for c = max(1, cx-radius):min(W, cx+radius)
                    if (r-cy)^2 + (c-cx)^2 <= radius^2
                        frame(r,c) = 200;
                    end
                end
            end
            video(:,:,f) = frame;
            % Update position with bounce
            cx = cx + dx; cy = cy + dy;
            if cx + radius >= W || cx - radius <= 1, dx = -dx; end
            if cy + radius >= H || cy - radius <= 1, dy = -dy; end
        end

    case 'static'
        % Static scene - no motion, tests intra coding only
        frame = uint8(repmat(linspace(30, 200, W), H, 1));
        for f = 1:num_frames
            video(:,:,f) = frame;
        end

    case 'checkerboard'
        % High spatial frequency - hard to compress
        sq = 4;  
        frame = zeros(H, W);
        for r = 1:H
            for c = 1:W
                if mod(floor((r-1)/sq) + floor((c-1)/sq), 2) == 0
                    frame(r,c) = 200;
                else
                    frame(r,c) = 50;
                end
            end
        end
        for f = 1:num_frames
            video(:,:,f) = uint8(frame);
        end

    case 'random_noise'
        % Random noise - worst case for compression
        for f = 1:num_frames
            video(:,:,f) = uint8(randi([0 255], H, W));
        end

    otherwise
        error('Unknown video type: %s', type);
end

fprintf('    Generated "%s" video: %d frames, %dx%d pixels\n', type, num_frames, H, W);
end
