% Reproduce the numbers in chapter 86 of Error Correction Coding, "Viterbi Decoder Architecture".
%
%   octave --no-window-system --norc --quiet octave/ch86_viterbi_decoder_architecture.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge packages. It is the Octave twin of
% python/ch86_viterbi_decoder_architecture.py and prints the same lines, which tools/compare-routes.sh
% checks.
%
% A code is a structure with its generators, its memory m and two tables over the states. Row s + 1 belongs
% to state s and column d + 1 to the branch that drops the bit d. before holds the state it leaves and pair
% its output pair 2 v1 + v2. Path metrics are rows of whole numbers, one column for each state, so that
% many sets of metrics take one tick together.

1;
addpath (fullfile (fileparts (mfilename ('fullpath')), 'common'));

function show (label, value)
  global STATED USED
  stated = 'nothing';
  if (isKey (STATED, label))
    stated = STATED(label);
  end
  USED{end+1} = label;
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

function name = data_file (name)
  name = fullfile (fileparts (mfilename ('fullpath')), '..', 'data', 'ch86', name);
end

function read_stated ()
  global STATED USED
  STATED = containers.Map ();
  USED = {};
  rows = strsplit (fileread (data_file ('stated.txt')), "\n");
  for i = 1:numel (rows)
    row = rows{i};
    if (isempty (row) || row(1) == '#')
      continue;
    end
    cut = strfind (row, ': ')(end);
    STATED(row(1:cut-1)) = row(cut+2:end);
  end
end

function s = listed (form, values)
  s = strjoin (arrayfun (@(v) sprintf (form, v), values(:).', 'UniformOutput', false), ' ');
end

function n = ones_in (values)
  n = zeros (size (values));
  while (any (values(:)))
    n += mod (values, 2);
    values = floor (values / 2);
  end
end

function v = output (g1, g2, contents)
  v = 2 * mod (ones_in (bitand (contents, g1)), 2) + mod (ones_in (bitand (contents, g2)), 2);
end

function c = code (name, g1, g2, m)
  c = struct ('name', name, 'g1', g1, 'g2', g2, 'm', m, 'size', 2^m);
  contents = 2 * (0:c.size-1)' + [0 1];
  c.before = mod (contents, c.size);
  c.pair = output (g1, g2, contents);
end

% The four branch metrics for each row of quantized pairs, in the columns 1 + 2 v1 + v2.
function c = costs (y1, y2)
  zero1 = max (0, -y1);
  one1 = max (0, y1);
  zero2 = max (0, -y2);
  one2 = max (0, y2);
  c = [zero1 + zero2, zero1 + one2, one1 + zero2, one1 + one2];
end

% One tick for each row of metrics with the branch metrics in the row cost.
function [new, dropped, gaps] = tick (c, metrics, cost)
  first = metrics(:, c.before(:, 1) + 1) + cost(c.pair(:, 1) + 1);
  second = metrics(:, c.before(:, 2) + 1) + cost(c.pair(:, 2) + 1);
  new = min (first, second);
  dropped = second < first;
  gaps = second - first;
end

function best = least_weights (c)
  best = [0, Inf(1, c.size - 1)];
  weight = ones_in (c.pair);
  while (true)
    new = min (best(c.before(:, 1) + 1) + weight(:, 1)', best(c.before(:, 2) + 1) + weight(:, 2)');
    new(1) = 0;
    if (isequal (new, best))
      return;
    end
    best = new;
  end
end

function d = free_distance (c)
  d = least_weights (c)(2) + ones_in (output (c.g1, c.g2, 1));
end

function w = round_trip (c, x, y)
  before = mod (2 * x + y, c.size);
  w = least_weights (c)(before + 1) + ones_in (output (c.g1, c.g2, 2 * x + y)) + ones_in (output (c.g1, c.g2, x));
end

function part_tick ()
  head ('the work of one tick');
  states = 2^6;
  show ('64 states: additions, comparisons, decision bits', listed ('%d', [2 * states, states, states]));
end

function part_branch ()
  head ('branch metrics');
  show ('received +3 -2: metrics of 00 01 10 11', listed ('%d', costs (3, -2)));
  show ('received -1 +3: metrics of 00 01 10 11', listed ('%d', costs (-1, 3)));
  for q = 3:4
    top = 2^(q-1) - 1;
    [b, a] = meshgrid (-top:top);
    y = [a(:), b(:)];
    cost = costs (y(:, 1), y(:, 2));
    sizes = sum (abs (y), 2);
    signs = [1 1; 1 -1; -1 1; -1 -1];
    match = y * signs';
    contradicted = zeros (size (cost));
    for v = 1:4
      contradicted(:, v) = sum (abs (y) .* (y .* signs(v, :) < 0), 2);
    end
    show (sprintf ('%d bits: received pairs, metrics, equal to the sum of contradicted magnitudes', q), ...
          sprintf ('%d %d %d', rows (y), numel (cost), sum ((cost == contradicted)(:))));
    show (sprintf ('%d bits: metrics equal to the correlation form', q), sprintf ('%d', sum ((2 * cost == sizes - match)(:))));
    paired = cost(:, 1) + cost(:, 4) == sizes & cost(:, 2) + cost(:, 3) == sizes & min (cost, [], 2) == 0;
    show (sprintf ('%d bits: pairs with opposite metrics adding to the magnitudes and a smallest metric 0', q), ...
          sprintf ('%d', sum (paired)));
  end
end

function part_butterfly (codes)
  head ('butterflies');
  for i = 1:numel (codes)
    c = codes{i};
    half = c.size / 2;
    pairs = [c.pair(1:half, :), c.pair(half+1:end, :)];
    first = pairs(:, 1);
    shape = sum (all (pairs == [first, 3 - first, 3 - first, first], 2));
    show ([c.name ': butterflies, with labels c and its opposite'], sprintf ('%d %d', half, shape));
    show ([c.name ': butterflies with first label 00 01 10 11'], listed ('%d', sum (first == 0:3, 1)));
  end
  for row = 0:3
    show (sprintf ('171/133: first labels of butterflies %d to %d', 8 * row, 8 * row + 7), ...
          strjoin (cellstr (dec2bin (first(8*row+1:8*row+8), 2))', ' '));
  end
end

function part_select ()
  head ('one add, compare and select in bits');
  sum0 = mod (66 + 3, 64);
  sum1 = mod (61 + 0, 64);
  gap = mod (sum1 - sum0, 64);
  show ('true sums', sprintf ('%d %d', 66 + 3, 61 + 0));
  show ('stored metrics 66 and 61', [dec2bin(mod (66, 64), 6) ' ' dec2bin(mod (61, 64), 6)]);
  show ('stored sums', [dec2bin(sum0, 6) ' ' dec2bin(sum1, 6)]);
  show ('difference and its sign bit', [dec2bin(gap, 6) ' ' sprintf('%d', floor (gap / 32))]);
end

function found = reachable (c, top)
  [b, a] = meshgrid (-top:top);
  prices = costs (a(:), b(:));
  seen = zeros (1, c.size);
  now = seen;
  spread = widest = 0;
  while (! isempty (now))
    after = [];
    for i = 1:rows (prices)
      [new, ~, gaps] = tick (c, now, prices(i, :));
      new -= min (new, [], 2);
      spread = max (spread, max (new(:)));
      widest = max (widest, max (abs (gaps(:))));
      after = unique ([after; new], 'rows');
    end
    now = after(! ismember (after, seen, 'rows'), :);
    seen = [seen; now];
  end
  found = [rows(seen), spread, widest];
end

function [metrics, found] = strong_zeros (c, top, ticks)
  metrics = zeros (1, c.size);
  found = zeros (ticks, 2);
  for t = 1:ticks
    [metrics, ~, gaps] = tick (c, metrics, costs (top, top));
    found(t, :) = [max(metrics) - min(metrics), max(abs (gaps))];
  end
end

function part_spread (codes)
  head ('the spread of the path metrics');
  small = codes{1};
  seven = codes{4};
  show ('5/7: least weights into states 00 01 10 11', listed ('%d', least_weights (small)));
  for i = 1:numel (codes)
    c = codes{i};
    show ([c.name ': memory, D, free distance'], sprintf ('%d %d %d', c.m, max (least_weights (c)), free_distance (c)));
  end
  far = find (least_weights (seven) == 8) - 1;
  show ('171/133: states of weight 8', strjoin (cellstr (dec2bin (far, 6))', ' '));
  cases = {small, 1; small, 3; codes{2}, 1};
  for i = 1:3
    show (sprintf ('%s, largest value %d: sets of differences, largest spread, largest compared difference', ...
                   cases{i, 1}.name, cases{i, 2}), listed ('%d', reachable (cases{i, :})));
  end
  show ('5/7, value 3: metrics after 20 ticks of full strength zeros', listed ('%d', strong_zeros (small, 3, 20)));
  [metrics, found] = strong_zeros (seven, 3, 40);
  show ('171/133, value 3, full strength zeros: spread and compared difference reached', listed ('%d', found(end, :)));
  show ('171/133, value 3, full strength zeros: ticks until each is reached', ...
        sprintf ('%d %d', find (found(:, 1) == found(end, 1), 1), find (found(:, 2) == found(end, 2), 1)));
  words = {'False', 'True'};
  show ('171/133, value 3: metrics are 3 times the least weights', words{1 + isequal(metrics, 3 * least_weights (seven))});
end

function values = noisy (c, ticks)
  rng = PyRandom (8600);
  bits = rng.getrandbits (1, ticks);
  state = 0;
  sent = zeros (2, ticks);
  for t = 1:ticks
    contents = bits(t) * c.size + state;
    pair = output (c.g1, c.g2, contents);
    sent(:, t) = [1 - 2 * floor(pair / 2); 1 - 2 * mod(pair, 2)];
    state = floor (contents / 2);
  end
  sigma = 1 / sqrt (10 ^ 0.3);
  scaled = (sent(:) + rng.gauss (0, sigma, 2 * ticks)(:)) / 0.45;
  levels = sign (scaled) .* min (3, floor (abs (scaled) + 0.5));
  values = reshape (levels, 2, ticks)';
end

function [track, gaps_seen] = noise_track (c)
  values = [noisy(c, 200); repmat([3 3], 40, 1)];
  metrics = zeros (1, c.size);
  track = zeros (240, 2);
  gaps_seen = zeros (240, c.size);
  for t = 1:240
    [metrics, ~, gaps] = tick (c, metrics, costs (values(t, 1), values(t, 2)));
    track(t, :) = [max(metrics) - min(metrics), max(abs (gaps))];
    gaps_seen(t, :) = gaps;
  end
end

function part_modulo (codes)
  head ('wrapped metrics');
  small = codes{1};
  seven = codes{4};
  [track, gaps_seen] = noise_track (seven);
  show ('171/133 in 200 ticks of noise: largest spread, largest compared difference', listed ('%d', max (track(1:200, :))));
  show ('171/133 with 40 ticks of full strength zeros after it', listed ('%d', max (track)));
  for w = 4:6
    wrong = (mod (gaps_seen, 2^w) >= 2^(w-1)) != (gaps_seen < 0);
    show (sprintf ('171/133, %d bits: wrong decisions of 12800 in noise, of 2560 in zeros', w), ...
          sprintf ('%d %d', sum (wrong(1:200, :)(:)), sum (wrong(201:end, :)(:))));
  end
  right = true;
  for w = 2:8
    x = -2^w+1:2^w-1;
    right = right && isequal ((mod (x, 2^w) >= 2^(w-1)) == (x < 0), -2^(w-1) <= x & x < 2^(w-1));
  end
  words = {'False', 'True'};
  show ('sign bit right exactly from -2^(w-1) to 2^(w-1)-1, for w from 2 to 8', words{1 + right});
  cases = {small, 3; seven, 3; seven, 7; seven, 15};
  for i = 1:4
    [c, top] = cases{i, :};
    bound = free_distance (c) * top;
    show (sprintf ('%s, largest value %d: spread bounds, compared difference, metric bits', c.name, top), ...
          sprintf ('%d %d %d %d', 2 * c.m * top, max (least_weights (c)) * top, bound, numel (dec2bin (bound)) + 1));
  end
  metrics = strong_zeros (small, 3, 20);
  [new, ~, gaps] = tick (small, metrics, costs (3, 3));
  show ('5/7, metrics 0 9 6 9, received +3 +3: first and second sum of state 00', sprintf ('%d %d', new(1), new(1) + gaps(1)));
  show ('the difference in 5 bits and in 4 bits', [dec2bin(mod (gaps(1), 32), 5) ' ' dec2bin(mod (gaps(1), 16), 4)]);
  show ('5/7, metrics 0 9 6 9, received +3 +3: new metrics', listed ('%d', new));
  show ('171/133, value 3: the difference 30 in 6 bits and in 5 bits', [dec2bin(30, 6) ' ' dec2bin(30, 5)]);
  [new, dropped, gaps] = tick (small, [0 4 3 1], costs (3, -2));
  show ('5/7, metrics 0 4 3 1, received +3 -2: new metrics, dropped bits', [listed('%d', new) ' | ' listed('%d', dropped)]);
  show ('5/7, metrics 0 4 3 1, received +3 -2: second sums less first sums', listed ('%d', gaps));
end

% Four sums into each state, a row for each state, in the columns 1 + 2x + y.
function sums = two_ticks (c, metrics, first, second)
  sums = zeros (c.size, 4);
  for i = 0:3
    middle = c.before(:, floor (i / 2) + 1);
    start = c.before(middle + 1, mod (i, 2) + 1);
    sums(:, i + 1) = metrics(start + 1)' + first(c.pair(middle + 1, mod (i, 2) + 1) + 1)' ...
                     + second(c.pair(:, floor (i / 2) + 1) + 1)';
  end
end

function part_radix (codes)
  head ('two ticks in one step');
  show ('64 states, two ticks, radix 2: additions, comparisons', listed ('%d', [2*2*64, 2*64]));
  show ('64 states, two ticks, radix 4: branch sums, path sums, comparisons in parallel, in a tree', ...
        listed ('%d', [16, 4*64, 6*64, 3*64]));
  show ('64 states, three ticks, radix 8: branch sums, path sums, comparisons in parallel, in a tree', ...
        listed ('%d', [64, 8*64, 28*64, 7*64]));
  for i = 1:numel (codes)
    c = codes{i};
    show ([c.name ': weights of the three patterns of dropped bits 01 10 11'], ...
          listed ('%d', [round_trip(c, 0, 1), round_trip(c, 1, 0), round_trip(c, 1, 1)]));
  end
  c = codes{4};
  metrics = zeros (1, 64);
  same = widest = 0;
  values = [noisy(c, 200); repmat([3 3], 40, 1)];
  for t = 1:2:240
    first = costs (values(t, 1), values(t, 2));
    second = costs (values(t+1, 1), values(t+1, 2));
    [middle, early] = tick (c, metrics, first);
    [new, late] = tick (c, middle, second);
    [low, place] = min (two_ticks (c, metrics, first, second), [], 2);
    sums = two_ticks (c, metrics, first, second);
    from = c.before(sub2ind ([64 2], (1:64)', late' + 1));
    index = 2 * late' + early(from + 1)';
    same += sum (low == new' & place - 1 == index);
    widest = max (widest, max (max (sums, [], 2) - low));
    metrics = new;
  end
  show ('171/133: selections of 7680 equal to two steps of radix 2, largest difference of the four sums', ...
        sprintf ('%d %d', same, widest));
end

% The rows of a record as numbers, without its comment.
function R = read_counts (name)
  text = strsplit (strtrim (fileread (data_file (name))), "\n");
  text = text(cellfun (@(row) row(1) != '#', text));
  R = cell2mat (cellfun (@(row) sscanf (row, '%f')', text(:), 'UniformOutput', false));
end

function [rate, half] = interval (counts, words, k)
  mean1 = counts(2) / words;
  spread = counts(3) / words - mean1 * mean1;
  rate = mean1 / k;
  half = 1.96 * sqrt (spread / words) / k;
end

function x = crossing (points, level)
  x = NaN;
  for i = 1:rows (points) - 1
    r0 = points(i, 2);
    r1 = points(i+1, 2);
    if (r0 >= level && level > r1)
      x = points(i, 1) + (points(i+1, 1) - points(i, 1)) * log (r0 / level) / log (r0 / r1);
      return;
    end
  end
end

function half = log_ratio_error (counts, base, words)
  a = counts(2) / words;
  b = base(2) / words;
  spread = (counts(3) / words - a * a) / (a * a) + (base(3) / words - b * b) / (b * b) ...
           - 2 * (counts(4) / words - a * b) / (a * b);
  half = 1.96 * sqrt (spread / words);
end

function [lost, half] = loss (R, i, level)
  rate = @(k) [R(:, 1), R(:, 4 + 4 * k) ./ R(:, 2) / 1000];
  plain = rate (0);
  at = crossing (plain, level);
  lost = crossing (rate (i), level) - at;
  j = find (plain(:, 1) <= at, 1, 'last');
  slope = log (plain(j, 2) / plain(j+1, 2)) / (plain(j+1, 1) - plain(j, 1));
  half = 0;
  for n = [j, j + 1]
    half = max (half, log_ratio_error (R(n, 3+4*i:6+4*i), R(n, 3:6), R(n, 2)));
  end
  half /= slope;
end

function part_quantizer ()
  head ('quantized values');
  y = [1.13 -0.20 0.50 -1.71];
  show ('step 0.45, largest value 3: levels of 1.13 -0.20 0.50 -1.71', ...
        listed ('%d', sign (y) .* min (3, floor (abs (y) / 0.45 + 0.5))));
  names = {'seven levels', 'eight levels', 'fifteen levels'};
  tops = [3 -4 7];
  S = read_counts ('steps.txt');
  for i = 1:3
    points = S(S(:, 1) == tops(i), :);
    points = [points(:, 2), points(:, 9) ./ points(:, 3) / 1000];
    [low, at] = min (points(:, 2));
    show ([names{i} ' at 3 dB: best step tried, its bit error rate'], sprintf ('%.2f %.2e', points(at, 1), low));
    show ([names{i} ' at 3 dB: bit error rate at the smallest and the largest step tried'], ...
          sprintf ('%.2f %.2e %.2f %.2e', points(1, :), points(end, :)));
  end
  show ('unrounded on the same words: bit error rate', sprintf ('%.2e', S(1, 5) / S(1, 3) / 1000));
  R = read_counts ('loss.txt');
  for r = 1:rows (R)
    parts = cell (1, 4);
    for k = 0:3
      [rate, half] = interval (R(r, 3+4*k:6+4*k), R(r, 2), 1000);
      parts{k+1} = sprintf ('%.2e %.1e', rate, half);
    end
    show (sprintf ('%.1f dB, %d words: bit error rates and half intervals', R(r, 1), R(r, 2)), strjoin (parts, ' '));
  end
  show ('fewest wrong bits behind a rate', sprintf ('%d', min (R(:, 4:4:16)(:))));
  plain = [R(:, 1), R(:, 4) ./ R(:, 2) / 1000];
  show ('unrounded: dB at 1e-03 and at 1e-04', sprintf ('%.2f %.2f', crossing (plain, 1e-3), crossing (plain, 1e-4)));
  for i = 1:3
    for level = [1e-3 1e-4]
      [lost, half] = loss (R, i, level);
      show (sprintf ('%s: loss in dB at %.0e, half interval', names{i}, level), sprintf ('%.2f %.3f', lost, half));
    end
  end
  for level = [1e-3 1e-4]
    show (sprintf ('gain in dB over seven levels at %.0e, eight and fifteen levels', level),
          sprintf ('%.3f %.3f', loss (R, 1, level) - loss (R, 2, level), loss (R, 1, level) - loss (R, 3, level)));
  end
end

function value = rotated (value, m, places)
  for i = 1:places
    value = mod (2 * value, 2^m) + floor (value / 2^(m-1));
  end
end

function part_serial ()
  head ('fewer units than states');
  show ('64 states: clocks for one tick with 1, 4, 32 butterfly units', listed ('%d', 32 ./ [1 4 32]));
  for t = 0:3
    j = 0:3;
    show (sprintf ('8 states, tick %d: addresses read by butterflies 0 to 3', t), ...
          strtrim (sprintf ('%d,%d ', [rotated(2 * j, 3, t); rotated(2 * j + 1, 3, t)])));
  end
  for m = 2:8
    stays = low = parity = 0;
    j = 0:2^(m-1)-1;
    for t = 0:2*m-1
      a = rotated (2 * j, m, t);
      b = rotated (2 * j + 1, m, t);
      after = [rotated(j, m, t + 1); rotated(j + 2^(m-1), m, t + 1)];
      stays += sum (all (sort (after) == sort ([a; b])) & abs (a - b) == 2^mod (t, m));
      low += sum (mod (a, 2) != mod (b, 2));
      parity += sum (mod (ones_in (a), 2) != mod (ones_in (b), 2));
    end
    show (sprintf ('memory %d, %d ticks: butterflies, in place, apart by the lowest bit, apart by parity', m, 2 * m), ...
          sprintf ('%d %d %d %d', 2 * m * 2^(m-1), stays, low, parity));
  end
end

% The whole number under a name in the text of one design, or -1 if the name is not there.
function v = entry (body, name)
  found = regexp (body, ['"' name '": (\d+)'], 'tokens', 'once');
  v = -1;
  if (! isempty (found))
    v = str2double (found{1});
  end
end

function part_circuits ()
  head ('circuits');
  parts = regexp (fileread (data_file ('viterbi_gates.json')), '"([^"]+)": \{([^{}]*)\}', 'tokens');
  gates = containers.Map ();
  loops = containers.Map ();
  for i = 1:numel (parts)
    [name, body] = parts{i}{:};
    gates(name) = entry (body, 'two_input');
    loops(name) = entry (body, 'loop');
    around = '-';
    if (loops(name) >= 0)
      around = sprintf ('%d', loops(name));
    end
    show ([name ': two-input gates, flip-flops, levels, levels in the loop'], ...
          sprintf ('%d %d %d %s', gates(name), entry (body, 'flip_flops'), entry (body, 'depth'), around));
  end
  two = 'path_metrics2 Q=3 W=6';
  names = {'a tree of three', 'six comparisons'};
  for parallel = [1 0]
    four = sprintf ('path_metrics4 Q=3 W=6 PARALLEL=%d', parallel);
    show (['radix 4 with ' names{parallel + 1} ': levels less radix 2 in percent, rate ratio, gate ratio'], ...
          sprintf ('%.0f %.2f %.2f', 100 * (loops(four) / loops(two) - 1), 2 * loops(two) / loops(four), gates(four) / gates(two)));
  end
  bench = fileread (data_file ('bench.json'));
  body = regexp (bench, '"vectors": \{([^{}]*)\}', 'tokens', 'once'){1};
  rows1 = regexp (body, '"(\w+)": (\d+)', 'tokens');
  for i = 1:numel (rows1)
    show (['bench, ' rows1{i}{1}], rows1{i}{2});
  end
  wrong = regexp (bench, '"wrong_\w+": (\d+)', 'tokens');
  counts = regexp (bench, '"count": (\d+)', 'tokens');
  show ('bench: wrong outputs, faults planted, faults reported', ...
        sprintf ('%d %d %d', sum (cellfun (@(x) str2double (x{1}), wrong)), numel (counts), ...
                 sum (cellfun (@(x) str2double (x{1}) > 0, counts))));
end

function main ()
  global STATED USED
  read_stated ();
  codes = {code('5/7', 5, 7, 2), code('15/17', 13, 15, 3), code('23/35', 19, 29, 4), code('171/133', 121, 91, 6)};
  part_tick ();
  part_branch ();
  part_butterfly (codes);
  part_select ();
  part_spread (codes);
  part_modulo (codes);
  part_radix (codes);
  part_quantizer ();
  part_serial ();
  part_circuits ();
  unused = setdiff (keys (STATED), USED);
  if (! isempty (unused))
    printf ('stated but never computed: %s\n', strjoin (unused, ', '));
    exit (1);
  end
  printf ('All chapter 86 numbers reproduced.\n');
end

main ();
