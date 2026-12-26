% Reproduce the numbers in chapter 101 of Error Correction Coding, "LDPC Codes and Tanner Graphs".
%
% It prints the same lines as python/ch101_ldpc_codes_and_tanner_graphs.py and stops with an error
% at the first difference from the chapter. The cycles are counted here from products of the matrix
% with its transpose, and the girth from the number of paths that never turn back, where the Python
% script walks through the graph. It needs GNU Octave 7 or later and no packages.
%
%   octave --no-window-system --norc --quiet octave/ch101_ldpc_codes_and_tanner_graphs.m

1;

function show (label, value, stated)
  if (strcmp (value, stated))
    printf ('%s: %s (chapter: %s) ok\n', label, value, stated);
  else
    printf ('%s: %s (chapter: %s) DIFFERS\n', label, value, stated);
    exit (1);
  end
end

function head (title)
  printf ('== %s\n', title);
end

function s = listed (values, form = '%.0f')
  s = strjoin (arrayfun (@(v) sprintf (form, v + 0), values(:).', 'UniformOutput', false), ' ');
end

function out = records (name)
  here = fileparts (mfilename ('fullpath'));
  out = dlmread (fullfile (here, '..', 'data', 'ch101', [name '.txt']), ' ', 1, 0);
end

function H = block_rows (orders, row_weight)
  % One order in each row. Column j of block b is column orders(b, j) of the first block.
  [blocks, n] = size (orders);
  each = n / row_weight;
  H = zeros (blocks * each, n);
  for b = 1:blocks
    H(sub2ind (size (H), (b - 1) * each + floor (orders(b, :) / row_weight) + 1, 1:n)) = 1;
  end
end

function H = recorded (entry, n, row_weight)
  H = block_rows ([0:n - 1; entry(end - 2 * n + 1:end - n); entry(end - n + 1:end)], row_weight);
end

function H = matrix20 ()
  H = recorded (records ('small'), 20, 4);
end

function [R, pivots] = echelon (H)
  R = logical (H);
  pivots = [];
  r = 0;
  for j = 1:columns (R)
    p = find (R(r + 1:end, j), 1);
    if (isempty (p))
      continue
    end
    r += 1;
    R([r, r + p - 1], :) = R([r + p - 1, r], :);
    others = find (R(:, j));
    others(others == r) = [];
    R(others, :) = xor (R(others, :), repmat (R(r, :), numel (others), 1));
    pivots(end + 1) = j;
    if (r == rows (R))
      break
    end
  end
  R = double (R(1:r, :));
end

function r = rank2 (H)
  r = rows (echelon (H));
end

function v = fours (H)
  A = triu (H.' * H, 1);
  v = sum (A(:) .* (A(:) - 1)) / 2;
end

function v = sixes (H)
  % Closed walks over three columns, less those that use one row twice.
  A = H.' * H;
  A -= diag (diag (A));
  w = sum (H, 2);
  in_row = sum ((H * A) .* H, 2) / 2;
  v = sum (sum ((A * A) .* A)) / 6 - sum ((w - 2) .* in_row - w .* (w - 1) .* (w - 2) / 3);
end

function g = girth (H)
  % The first length at which two paths that never turn back join the same two nodes, doubled.
  by_bit = diag (sum (H, 1) - 1);
  by_check = diag (sum (H, 2) - 1);
  before = H.';
  now = H.' * H - diag (sum (H, 1));
  g = 0;
  steps = 2;
  while (any (now(:)))
    if (any (now(:) > 1))
      g = 2 * steps;
      return
    end
    if (mod (steps, 2) == 0)
      after = now * H.' - before * by_check;
    else
      after = now * H - before * by_bit;
    end
    before = now;
    now = after;
    steps += 1;
  end
end

function W = words (H)
  n = columns (H);
  [R, pivots] = echelon (H);
  free = setdiff (1:n, pivots);
  G = zeros (numel (free), n);
  for i = 1:numel (free)
    G(i, free(i)) = 1;
    G(i, pivots) = R(:, free(i)).';
  end
  k = numel (free);
  W = mod (mod (floor ((0:2 ^ k - 1).' ./ 2 .^ (0:k - 1)), 2) * G, 2);
  if (k == 0)
    W = zeros (1, n);
  end
end

function d = distance (H)
  w = sum (words (H), 2);
  d = min (w(w > 0));
  if (isempty (d))
    d = 0;
  end
end

function b = tree_bound (w, g)
  if (mod (g, 4) == 2)
    b = 1 + sum (w * (w - 1) .^ (0:(g - 2) / 4 - 1));
  else
    b = 2 * sum ((w - 1) .^ (0:g / 4 - 1));
  end
end

function s = weights (sizes)
  kinds = unique (sizes(:).');
  s = strjoin (arrayfun (@(v) sprintf ('%d:%d', v, sum (sizes(:) == v)), kinds, 'UniformOutput', false), ' ');
end

function v = levels (inputs)
  v = ceil (log2 (inputs));
end

function H = four_checks ()
  H = [1 1 1 0 0 0; 1 0 0 1 1 0; 0 1 0 1 0 1; 0 0 1 0 1 1];
end

function H = hamming ()
  H = [1 0 1 1 1 0 0; 1 1 0 1 0 1 0; 0 1 1 1 0 0 1];
end

function H = fano ()
  H = zeros (7);
  for i = 0:6
    H(i + 1, mod (i + [0, 1, 3], 7) + 1) = 1;
  end
end

function H = pairs_and_matchings ()
  pairs = nchoosek (1:6, 2);
  chosen = nchoosek (1:15, 3);
  H = [];
  for i = 1:rows (chosen)
    if (numel (unique (pairs(chosen(i, :), :))) == 6)
      H(end + 1, chosen(i, :)) = 1;
    end
  end
end

function opening ()
  head ('Four checks on six bits');
  H = four_checks ();
  show ('ones by rows, by columns', sprintf ('%d, %d', sum (sum (H, 2)), sum (sum (H, 1))), '12, 12');
  W = sortrows (words (H));
  show ('rank, code words', sprintf ('%d, %d', rank2 (H), rows (W)), '3, 8');
  show ('code words', strjoin (cellstr (char (W + '0')).', ' '), ...
        '000000 000111 011001 011110 101010 101101 110011 110100');
  show ('design rate, true rate', sprintf ('%.4f, %.4f', 1 - 4 / 6, 1 - 3 / 6), '0.3333, 0.5000');
  show ('cycles of length 4 and 6, girth, distance', listed ([fours(H), sixes(H), girth(H), distance(H)]), '0 4 6 3');
end

function construction ()
  head ('Gallager''s construction, n = 20');
  entry = records ('small');
  H = matrix20 ();
  show ('permutation of block 2', listed (entry(2:21)), '13 0 8 16 3 5 12 19 6 14 18 10 4 1 17 9 2 7 15 11');
  show ('permutation of block 3', listed (entry(22:41)), '4 16 14 1 8 17 3 7 0 13 19 9 11 5 12 2 15 6 10 18');
  show ('row 6 holds columns', listed (find (H(6, :)) - 1), '1 4 13 16');
  show ('swaps tried', sprintf ('%d', entry(1)), '148');
  show ('rows, ones, row weights, column weights', ...
        sprintf ('%d, %d, %s, %s', rows (H), sum (H(:)), weights (sum (H, 2)), weights (sum (H, 1))), '15, 60, 4:15, 3:20');
  r = rank2 (H);
  show ('rank, design rate, true rate', sprintf ('%d, %.2f, %.2f', r, 1 - 15 / 20, 1 - r / 20), '13, 0.25, 0.35');
  show ('cycles of length 4 and 6, girth, distance', listed ([fours(H), sixes(H), girth(H), distance(H)]), '0 44 6 4');
  draws = records ('draws');
  show ('random (3, 6) draws whose rank is m - 2', ...
        strjoin (arrayfun (@(i) sprintf ('%d/%d', draws(i, 8), draws(i, 4)), 1:4, 'UniformOutput', false), ' '), ...
        '10000/10000 10000/10000 10000/10000 10000/10000');
  show ('mean number of equal column pairs at n = 1008', sprintf ('%.3f', 1008 * 5 / 2 * (5 / 1007) ^ 2), '0.062');
end

function sparse_and_dense ()
  head ('One code, two matrices');
  H = matrix20 ();
  R = echelon (H);
  show ('n = 20: rows, ones, cycles of length 4', sprintf ('%d, %d, %d', rows (R), sum (R(:)), fours (R)), '13, 50, 53');
  names = {'False', 'True'};
  show ('both matrices give the same words', names{isequal (sortrows (words (H)), sortrows (words (R))) + 1}, 'True');
  H = recorded (records ('large')(3, :), 1008, 6);
  R = echelon (H);
  ones_ = sum (R(:));
  show ('n = 1008: rows, ones', sprintf ('%d, %d', rows (H), sum (H(:))), '504, 3024');
  show ('n = 1008, reduced: rows, ones, ratio', sprintf ('%d, %d, %.1f', rows (R), ones_, ones_ / 3024), '502, 70034, 23.2');
  show ('share of ones', sprintf ('%.1f%% %.1f%%', 100 * 3024 / (504 * 1008), 100 * ones_ / (502 * 1008)), '0.6% 13.8%');
  show ('half of the places of 504 x 1008', sprintf ('%d', 504 * 1008 / 2), '254016');
  widest = max (sum (R, 2));
  show ('XOR gates and levels, sparse', sprintf ('%d, %d', sum (sum (H, 2) - 1), levels (6)), '2520, 3');
  show ('XOR gates, widest row, levels, reduced', sprintf ('%d, %d, %d', sum (sum (R, 2) - 1), widest, levels (widest)), ...
        '69532, 290, 9');
  show ('wires for six-bit messages both ways', sprintf ('%d', 3024 * 2 * 6), '36288');
end

function [edges, share, mean_] = fractions (degree, number)
  edges = sum (degree .* number);
  share = degree .* number / edges;
  mean_ = 1 / sum (share ./ degree);
end

function degrees ()
  head ('Degree distributions');
  H = hamming ();
  show ('the (7,4) matrix: columns, rows', sprintf ('%s, %s', weights (sum (H, 1)), weights (sum (H, 2))), '1:3 2:3 3:1, 4:3');
  [edges, share, mean_] = fractions ([1, 2, 3], [3, 3, 1]);
  show ('edges, edge fractions, mean', sprintf ('%d, %s, %.4f', edges, listed (share, '%.2f'), mean_), ...
        '12, 0.25 0.50 0.25, 1.7143');
  show ('sum of fraction over degree, rate', sprintf ('%.4f, %.4f', 1 / mean_, 1 - mean_ / 4), '0.5833, 0.5714');
  show ('cycles of length 4 and 6, girth, distance', listed ([fours(H), sixes(H), girth(H), distance(H)]), '3 4 4 3');
  [edges, share, mean_] = fractions ([2, 3, 8], [500, 300, 200]);
  show ('500, 300, 200 bits of degree 2, 3, 8', sprintf ('%d, %s, %.2f', edges, listed (share, '%.4f'), mean_), ...
        '3500, 0.2857 0.2571 0.4571, 3.50');
  show ('checks of degree 7, rate', sprintf ('%d, %.2f', edges / 7, 1 - mean_ / 7), '500, 0.50');
end

function cycles ()
  head ('Short cycles');
  D = records ('draws');
  n = D(:, 1);
  theory = 37.5 * n ./ (n - 1);
  average = D(:, 5) ./ D(:, 4);
  spread = sqrt ((D(:, 6) ./ D(:, 4) - average .^ 2) ./ D(:, 4));
  show ('lengths', listed (n), '96 204 504 1008');
  show ('mean by the theorem', listed (theory, '%.2f'), '37.89 37.68 37.57 37.54');
  show ('mean of the draws', listed (average, '%.2f'), '37.86 37.63 37.56 37.40');
  show ('standard error', listed (spread, '%.2f'), '0.06 0.06 0.06 0.06');
  show ('difference in standard errors', listed ((average - theory) ./ spread, '%.1f'), '-0.6 -0.9 -0.2 -2.2');
  show ('draws without a cycle of length 4', listed (D(:, 7)), '0 0 0 0');
  C = records ('counts');
  show ('fewest and most in one draw', sprintf ('%d, %d', min (C(:, 2)), max (C(:, 2))), '15, 65');
  L = records ('large');
  stated = {'0: 35 122 4 2', '68: 0 129 6 4', '404: 0 0 8 6'};
  for i = 1:3
    H = recorded (L(i, :), 1008, 6);
    g = girth (H);
    show ('n = 1008, swaps tried: cycles of 4 and 6, girth, bound', ...
          sprintf ('%d: %s', L(i, 1), listed ([fours(H), sixes(H), g, tree_bound(3, g)])), stated{i});
    show ('rank at this stage', sprintf ('%d', rank2 (H)), '502');
  end
end

function bounds ()
  head ('The bound on the distance');
  names = {'four checks', 'seven lines', 'n = 20', 'pairs and matchings'};
  matrices = {four_checks(), fano(), matrix20(), pairs_and_matchings()};
  stated = {'6 4 2 3 3 6 3 3', '7 7 3 4 3 6 4 4', '20 15 3 13 7 6 4 4', '15 15 3 10 5 8 6 6'};
  for i = 1:4
    H = matrices{i};
    [m, n] = size (H);
    w = min (sum (H, 1));
    r = rank2 (H);
    g = girth (H);
    show ([names{i} ': n, m, column weight, rank, k, girth, bound, distance'], ...
          listed ([n, m, w, r, n - r, g, tree_bound(w, g), distance(H)]), stated{i});
  end
  show ('bound for column weight 3, girth 6 to 14', listed (arrayfun (@(g) tree_bound (3, g), 6:2:14)), '4 6 10 14 22');
  every = mod (floor ((0:15) ./ 2 .^ (0:3).'), 2);
  every = every(:, sum (every, 1) >= 2);
  of_girth = zeros (1, 6);
  broken = equal = 0;
  N = columns (every);
  for a = 1:N
    for b = a:N
      for c = b:N
        for d = c:N
          for e = d:N
            H = every(:, [a, b, c, d, e]);
            g = girth (H);
            least = distance (H);
            of_girth(g) += 1;
            broken += least < tree_bound (2, g);
            equal += least == tree_bound (2, g);
          end
        end
      end
    end
  end
  show ('4 x 5 matrices with columns of weight 2 to 4', sprintf ('%d', sum (of_girth)), '3003');
  show ('girth 4, girth 6, broken, met with equality', listed ([of_girth(4), of_girth(6), broken, equal]), '2997 6 0 2547');
end

function examples ()
  head ('Worked examples and exercises');
  sizes = [1, 3 * 5 * (2 * 5) .^ (0:2)];
  show ('bits in the tree, weights 3 and 6', listed (sizes), '1 15 150 1500');
  show ('running total', listed (cumsum (sizes)), '1 16 166 1666');
  alone = (2 * 0.1 * 0.9) ^ 2;
  shared = 0.1 * 0.9 ^ 2 + 0.9 * 0.1 ^ 2;
  show ('two checks misled, apart and with a shared bit', sprintf ('%.4f %.4f %.1f', alone, shared, shared / alone), ...
        '0.0324 0.0900 2.8');
  entry = records ('small');
  entry([22, 23]) = entry([23, 22]);
  H = recorded (entry, 20, 4);
  show ('columns 0 and 1 swapped in block 3: rows 12 and 15', ...
        [listed(find (H(12, :)) - 1) ', ' listed(find (H(15, :)) - 1)], '1 7 13 17, 0 5 10 19');
  [a, b] = find (triu (H.' * H, 1) > 1);
  found = arrayfun (@(i) sprintf ('%d %d in %s', a(i) - 1, b(i) - 1, listed (find (H(:, a(i)) & H(:, b(i))))), ...
                    1:numel (a), 'UniformOutput', false);
  show ('pairs of columns that share two rows', strjoin (found, '; '), '1 13 in 6 12');
  pairs = nchoosek (1:5, 2);
  H = zeros (5, 10);
  for j = 1:10
    H(pairs(j, :), j) = 1;
  end
  show ('five checks: ones, rank, girth, distance', listed ([sum(H(:)), rank2(H), girth(H), distance(H)]), '20 4 6 3');
  H = [1 1 0 0; 0 1 1 0; 0 0 1 1];
  show ('a chain of three checks: girth, distance', listed ([girth(H), distance(H)]), '0 4');
  show ('edge fractions 0.3, 0.3, 0.4 on 2, 3, 10: mean, rate with checks of 8', ...
        sprintf ('%.4f, %.4f', 1 / (0.15 + 0.1 + 0.04), 1 - 1 / 0.29 / 8), '3.4483, 0.5690');
  show ('bit nodes of degree 2, 3, 10', listed ([0.15, 0.1, 0.04] / 0.29, '%.4f'), '0.5172 0.3448 0.1379');
  show ('mean of the cycles of length 4 for weights 4 and 8', sprintf ('%.1f', 6 * 49 / 2), '147.0');
  show ('n = 2040, weights 3 and 6: edges, gates', sprintf ('%d, %d', 2040 * 3, 1020 * 5), '6120, 5100');
  show ('n = 2040, weights 4 and 8: edges, gates, bound', sprintf ('%d, %d, %d', 2040 * 4, 1020 * 7, tree_bound (4, 6)), ...
        '8160, 7140, 5');
end

opening ();
construction ();
sparse_and_dense ();
degrees ();
cycles ();
bounds ();
examples ();
printf ('All chapter 101 numbers reproduced.\n');
