function [grid_data, grid_x, grid_y, pixel_size, forward_map, reverse_map] = D5_grid_from_surface_function(x, y, data)
% SORT POINTS TO GRID WITH PERFECT BIDIRECTIONAL MAPPING

% Ensure inputs are column vectors
x = x(:);
y = y(:);

% Get dimensions
N = length(x);
if size(data, 1) ~= N
    error('Number of rows in data (%d) must match length of x and y (%d)', size(data,1), N);
end
T = size(data, 2);

% Save original positions for final mapping
x_original = x;
y_original = y;

% Track which vertices have NaN data in input
nan_input = isnan(data(:, 1));
fprintf('Input data: %d vertices have NaN values\n', sum(nan_input));

% ------------------------------------------------------------------------
% STEP 1: Create grid
% ------------------------------------------------------------------------
x_range = range(x);
y_range = range(y);

avg_spacing = sqrt((x_range * y_range) / N);

min_cells = N;
aspect_ratio = y_range / x_range;

n_rows = ceil(sqrt(min_cells * aspect_ratio));
n_cols = ceil(min_cells / n_rows);

target_cells = round(N * 1.7);
while n_rows * n_cols < target_cells
    if n_rows * 0.8 < n_cols
        n_rows = n_rows + 1;
    else
        n_cols = n_cols + 1;
    end
end

x_min = min(x);
x_max = max(x);
y_min = min(y);
y_max = max(y);

grid_x = linspace(x_min, x_max, n_cols);
grid_y = linspace(y_min, y_max, n_rows);

if n_cols > 1
    pixel_size_x = (grid_x(end) - grid_x(1)) / (n_cols - 1);
else
    pixel_size_x = 1;
end

if n_rows > 1
    pixel_size_y = (grid_y(end) - grid_y(1)) / (n_rows - 1);
else
    pixel_size_y = 1;
end
pixel_size = [pixel_size_x, pixel_size_y];

% ------------------------------------------------------------------------
% STEP 2: Initial assignment
% ------------------------------------------------------------------------

fprintf('Assigning %d vertices to unique grid cells...\n', N);

vertex_grid = zeros(N, 2);
grid_vertex = zeros(n_rows, n_cols);

grid_data = NaN(n_rows, n_cols, T);

% Precompute circular search patterns
max_search_radius = round(min(n_rows, n_cols) / 2);
offsets_by_priority = cell(1, max_search_radius);

for r = 1:max_search_radius
    all_offsets = bresenham_circle_offsets(r);
    offsets_by_priority{r} = all_offsets;
end

center_x = mean(x);
center_y = mean(y);
dist_from_center = sqrt((x - center_x).^2 + (y - center_y).^2);
[~, priority_order] = sort(dist_from_center);

for idx = 1:N
    i = priority_order(idx);

    [~, col_idx] = min(abs(grid_x - x(i)));
    [~, row_idx] = min(abs(grid_y - y(i)));

    if grid_vertex(row_idx, col_idx) ~= 0
        found = false;

        for radius = 1:max_search_radius
            offsets = offsets_by_priority{radius};

            for k = 1:size(offsets, 1)
                nr = row_idx + offsets(k, 1);
                nc = col_idx + offsets(k, 2);

                if nr >= 1 && nr <= n_rows && nc >= 1 && nc <= n_cols
                    if grid_vertex(nr, nc) == 0
                        row_idx = nr;
                        col_idx = nc;
                        found = true;
                    end
                end

                if found
                    break;
                end
            end
            if found
                break;
            end
        end

        if ~found
            error('perfectMapping: could not place vertex %d (x=%.4f, y=%.4f) within max_search_radius %d', ...
                i, x(i), y(i), max_search_radius);
        end
    end

    % Assign vertex to cell
    vertex_grid(i, :) = [row_idx, col_idx];
    grid_vertex(row_idx, col_idx) = i;

    % Store data
    grid_data(row_idx, col_idx, :) = data(i, :);
end

fprintf('Initial assignment complete\n');

% Check initial NaN count
initial_nan = 0;
for i = 1:N
    row = vertex_grid(i, 1);
    col = vertex_grid(i, 2);
    if isnan(grid_data(row, col, 1))
        initial_nan = initial_nan + 1;
    end
end
fprintf('  Initial grid NaN cells (with vertices): %d\n', initial_nan);

% ------------------------------------------------------------------------
% STEP 3: Interpolation for continuity
% ------------------------------------------------------------------------

fprintf('\n=== Interpolation for continuity ===\n');

grid_data_interp = grid_data;
is_interpolated = false(n_rows, n_cols);
interp_neighbors = cell(n_rows, n_cols);

% Identify main component
inbetween_data = grid_data;

neighbor_criterium = [4 5 6 7 8]; % make more conservative with each iteration

% Fill holes
total_filled = 0;
for iter = 1:length(neighbor_criterium)
    [empty_rows, empty_cols] = find(isnan(inbetween_data(:, :, 1)));
    if isempty(empty_rows)
        break;
    end

    filled_this_iter = 0;
    for k = 1:length(empty_rows)
        r = empty_rows(k);
        c = empty_cols(k);

        neighbor_count = 0;
        neighbor_vals = [];
        neighbor_weights = [];
        neighbor_indices = [];

        for dr = -1:1
            for dc = -1:1
                if dr == 0 && dc == 0
                    continue;
                end
                nr = r + dr;
                nc = c + dc;
                if nr >= 1 && nr <= n_rows && nc >= 1 && nc <= n_cols
                    if ~isnan(inbetween_data(nr, nc, 1))
                        neighbor_count = neighbor_count + 1;
                        dist = sqrt(dr^2 + dc^2);
                        weight = 1 / (dist^2 + eps);
                        neighbor_vals = [neighbor_vals; squeeze(inbetween_data(nr, nc, :))'];
                        neighbor_weights = [neighbor_weights; weight];
                        neighbor_indices = [neighbor_indices; (nr-1)*n_cols + nc];
                    end
                end
            end
        end

        if neighbor_count >= 4
            neighbor_weights = neighbor_weights / sum(neighbor_weights);
            interp_val = zeros(1, T);
            for i = 1:length(neighbor_weights)
                interp_val = interp_val + neighbor_weights(i) * neighbor_vals(i, :);
            end
            grid_data_interp(r, c, :) = interp_val;
            is_interpolated(r, c) = true;
            interp_neighbors{r, c} = neighbor_indices;
            filled_this_iter = filled_this_iter + 1;
            total_filled = total_filled + 1;
        end
    end

    fprintf('  Iteration %d: filled %d cells\n', iter, filled_this_iter);

    if filled_this_iter == 0
        break;
    end

    inbetween_data = grid_data_interp;
end

nan_mask = isnan(grid_data_interp(:,:,1));
cc = bwconncomp(nan_mask, 4);
for cl = 1:cc.NumObjects
    if size(cc.PixelIdxList{cl},1) > 85    % empirically found cutoff (Marlon): skip large background holes
        continue;
    else
        for iter = 1:30
            for idx = cc.PixelIdxList{cl}'
                [r, c] = ind2sub(size(nan_mask),idx);

                if isnan(grid_data_interp(r,c,1))
                    neighbor_count = 0;
                    neighbor_vals = [];
                    neighbor_weights = [];
                    neighbor_indices = [];

                    for dr = -1:1
                        for dc = -1:1
                            if dr == 0 && dc == 0
                                continue;
                            end
                            nr = r + dr;
                            nc = c + dc;
                            if nr >= 1 && nr <= n_rows && nc >= 1 && nc <= n_cols
                                if ~isnan(grid_data_interp(nr, nc, 1))
                                    neighbor_count = neighbor_count + 1;
                                    dist = sqrt(dr^2 + dc^2);
                                    weight = 1 / (dist^2 + eps);
                                    neighbor_vals = [neighbor_vals; squeeze(grid_data_interp(nr, nc, :))'];
                                    neighbor_weights = [neighbor_weights; weight];
                                    neighbor_indices = [neighbor_indices; (nr-1)*n_cols + nc];
                                end
                            end
                        end
                    end

                    if neighbor_count >= 3
                        neighbor_weights = neighbor_weights / sum(neighbor_weights);
                        interp_val = zeros(1, T);
                        for i = 1:length(neighbor_weights)
                            interp_val = interp_val + neighbor_weights(i) * neighbor_vals(i, :);
                        end
                        grid_data_interp(r, c, :) = interp_val;
                        is_interpolated(r, c) = true;
                        interp_neighbors{r, c} = neighbor_indices;
                        filled_this_iter = filled_this_iter + 1;
                        total_filled = total_filled + 1;
                    end
                end
            end
        end
    end
end

grid_data_final = grid_data_interp;

% ------------------------------------------------------------------------
% STEP 4: Final NaN count
% ------------------------------------------------------------------------

final_nan = 0;
for i = 1:N
    row = vertex_grid(i,1);
    col = vertex_grid(i,2);
    if isnan(grid_data_final(row, col, 1))
        final_nan = final_nan + 1;
    end
end
fprintf('  Final: %d vertices have NaN in their grid cell\n', final_nan);
fprintf('  Input NaN vertices: %d\n', sum(nan_input));
fprintf('  Additional NaNs created: %d\n', final_nan - sum(nan_input));

% ------------------------------------------------------------------------
% STEP 5: Statistics
% ------------------------------------------------------------------------

filled_cells = sum(~isnan(grid_data_final(:, :, 1)), 'all');
empty_cells = (n_rows * n_cols) - filled_cells;
interp_count = sum(is_interpolated(:));

fprintf('\nFinal grid statistics:\n');
fprintf('  Grid: %d x %d = %d cells\n', n_rows, n_cols, n_rows * n_cols);
fprintf('  Grid spacing: %.3f x %.3f mm\n', pixel_size_x, pixel_size_y);
fprintf('  Filled cells: %d (%.1f%% of total)\n', filled_cells, 100*filled_cells/(n_rows*n_cols));
fprintf('  Empty cells: %d (%.1f%% of total)\n', empty_cells, 100*empty_cells/(n_rows*n_cols));
fprintf('  Interpolated cells: %d (%.1f%% of filled)\n', interp_count, 100*interp_count/filled_cells);
fprintf('  Vertices with unique cells: %d / %d\n', length(unique(grid_vertex))-1, N);

% ------------------------------------------------------------------------
% STEP 6: Build forward mapping
% ------------------------------------------------------------------------

forward_map = struct();
forward_map.vertex_to_cell    = vertex_grid;
forward_map.cell_to_vertices  = grid_vertex;
forward_map.grid_size         = [n_rows, n_cols];
forward_map.n_vertices        = N;
forward_map.vertex_positions  = [x_original, y_original];
forward_map.grid_x            = grid_x;
forward_map.grid_y            = grid_y;
forward_map.has_data          = ~isnan(grid_data_final(:, :, 1));
forward_map.is_interpolated   = is_interpolated;
forward_map.interp_neighbors  = interp_neighbors;
forward_map.n_time            = T;
forward_map.is_unique_mapping = true;
forward_map.grid_spacing      = pixel_size;

grid_data = grid_data_final;

% ------------------------------------------------------------------------
% STEP 7: Reverse mapping
% ------------------------------------------------------------------------

reverse_map = @(grid_in) reverseTransformPerfect(grid_in, forward_map);
end

% =========================================================================
% Helper function for reverse mapping
% =========================================================================
function grid_out = reverseTransformPerfect(grid_in, forward_map)
if ndims(grid_in) == 2
    [n_rows, n_cols] = size(grid_in);
    n_time = 1;
    grid_in = reshape(grid_in, [n_rows, n_cols, 1]);
else
    [n_rows, n_cols, n_time] = size(grid_in);
end

N = forward_map.n_vertices;
grid_out = zeros(N, n_time);

for i = 1:N
    row = forward_map.vertex_to_cell(i, 1);
    col = forward_map.vertex_to_cell(i, 2);

    if n_time == 1
        grid_out(i) = grid_in(row, col);
    else
        grid_out(i, :) = squeeze(grid_in(row, col, :))';
    end
end
end

%% function circle

function offsets = bresenham_circle_offsets(radius)
% Generate relative offsets for a circle of given radius
% Returns all (dr, dc) offset pairs on the circle perimeter

offsets = [];
x = 0;
y = radius;
d = 3 - 2 * radius;

while x <= y
    % Generate all 8 symmetric points from the one octant (x,y)
    % These cover all 4 quadrants:
    % Quadrant 1: (x,y) and (y,x)
    % Quadrant 2: (-x,y) and (-y,x)
    % Quadrant 3: (-x,-y) and (-y,-x)
    % Quadrant 4: (x,-y) and (y,-x)

    offsets = [offsets;
        x,   y;    % Q1
        y,   x;    % Q1 (diagonal reflection)
        -x,  y;    % Q2
        -y,  x;    % Q2 (diagonal reflection)
        -x, -y;    % Q3
        -y, -x;    % Q3 (diagonal reflection)
        x,  -y;    % Q4
        y,  -x     % Q4 (diagonal reflection)
        ];

    % Update decision parameter for next point on the circle
    if d < 0
        d = d + 4 * x + 6;
    else
        d = d + 4 * (x - y) + 10;
        y = y - 1;
    end
    x = x + 1;
end

% Remove duplicates (happens at axes and diagonals)
offsets = unique(offsets, 'rows');
end