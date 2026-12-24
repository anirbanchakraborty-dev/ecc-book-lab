% Reproduce the numbers in chapter 87 of Error Correction Coding, "Survivor Memory and High-Speed Viterbi".
%
%   octave --no-window-system --norc --quiet octave/ch87_survivor_memory_and_high_speed_viterbi.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge packages. It is the Octave twin of
% python/ch87_survivor_memory_and_high_speed_viterbi.py and prints the same lines, which
% tools/compare-routes.sh checks.
%
% A code is a structure with its generators, its memory m and two tables over the states. Row s + 1 belongs
% to state s and column d + 1 to the branch that drops the bit d. before holds the state it leaves and pair
% its output pair 2 v1 + v2. Row t of a table of decisions holds the bits that the survivors of the states
% drop at tick t, counted from 1.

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
  name = fullfile (fileparts (mfilename ('fullpath')), '..', 'data', 'ch87', name);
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
function c = costs (y)
  zero = max (0, -y);
  one = max (0, y);
  c = [zero(:, 1) + zero(:, 2), zero(:, 1) + one(:, 2), one(:, 1) + zero(:, 2), one(:, 1) + one(:, 2)];
end

% One tick for each row of metrics, with a row of branch metrics for each.
function [new, dropped] = tick (c, metrics, cost)
  first = metrics(:, c.before(:, 1) + 1) + cost(:, c.pair(:, 1) + 1);
  second = metrics(:, c.before(:, 2) + 1) + cost(:, c.pair(:, 2) + 1);
  new = min (first, second);
  dropped = second < first;
end

function [words, best, metrics] = decisions (c, values, start)
  metrics = zeros (1, c.size);
  if (nargin > 2)
    metrics(:) = Inf;
    metrics(start + 1) = 0;
  end
  words = zeros (rows (values), c.size);
  best = zeros (rows (values), 1);
  cost = costs (values);
  for t = 1:rows (values)
    [metrics, words(t, :)] = tick (c, metrics, cost(t, :));
    [~, best(t)] = min (metrics);
  end
  best -= 1;
end

function states = trace (words, t, state, steps)
  states = state;
  for i = t:-1:t-steps+1
    state = mod (2 * state + words(i, state + 1), columns (words));
    states(end+1) = state;
  end
end

function y = hard (pairs)
  y = 1 - 2 * (cell2mat (pairs(:)) - '0');
end

% The survivor registers one tick later, column i + 1 holding the message bit of i ticks ago.
function new = exchanged (registers, dropped)
  size1 = rows (registers);
  s = (0:size1-1)';
  from = mod (2 * s + dropped(:), size1) + 1;
  new = [s >= size1 / 2, registers(from, 1:end-1)];
end

function w = least_weights (c)
  w = [0, Inf(1, c.size - 1)];
  while (true)
    new = lighter (c, w, ones_in (c.pair));
    if (isequal (new, w))
      return;
    end
    w = new;
  end
end

function new = lighter (c, w, weight)
  new = min (w(c.before(:, 1) + 1) + weight(:, 1)', w(c.before(:, 2) + 1) + weight(:, 2)');
end

function s = bits_of (row)
  s = char (row + '0');
end

function part_run (small)
  head ('one run of the code 5/7');
  state = 0;
  sent = {};
  for bit = [1 0 1 1 0 0]
    sent{end+1} = dec2bin (output (small.g1, small.g2, 4 * bit + state), 2);
    state = floor ((4 * bit + state) / 2);
  end
  show ('sent pairs of 1011 and two zeros', strjoin (sent, ' '));
  values = hard ({'10', '01', '00', '10', '00', '11'});
  words = decisions (small, values, 0);
  metrics = [0 Inf Inf Inf];
  registers = zeros (4, 6);
  for t = 1:6
    metrics = tick (small, metrics, costs (values(t, :)));
    registers = exchanged (registers, words(t, :));
    parts = cell (1, 4);
    for s = 1:4
      parts{s} = '-';
      if (! isinf (metrics(s)))
        parts{s} = sprintf ('%d/%d/%s', metrics(s), words(t, s), bits_of (registers(s, t:-1:1)));
      end
    end
    show (sprintf ('tick %d: metric/dropped bit/register of states 00 01 10 11', t), strjoin (parts, ' '));
  end
  states = trace (words, 6, 0, 6);
  show ('states met by the traceback from 00', strjoin (cellstr (dec2bin (states, 2))', ' '));
  show ('bits read by the traceback, last tick first', listed ('%d', floor (states(1:6) / 2)));
end

function h = merge (words, t, deepest)
  alive = 0:columns (words)-1;
  for h = 0:deepest
    if (numel (alive) == 1)
      return;
    end
    alive = unique (mod (2 * alive + words(t - h, alive + 1), columns (words)));
  end
  h = deepest + 1;
end

function values = flipped (small, ticks)
  rng = PyRandom (8700);
  bits = rng.getrandbits (1, ticks);
  state = 0;
  sent = zeros (2, ticks);
  for t = 1:ticks
    pair = output (small.g1, small.g2, 4 * bits(t) + state);
    sent(:, t) = [floor(pair / 2); mod(pair, 2)];
    state = floor ((4 * bits(t) + state) / 2);
  end
  wrong = rng.random (2 * ticks)(:) < 0.06;
  values = reshape (1 - 2 * mod (sent(:) + wrong, 2), 2, ticks)';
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

function part_merge (small, seven)
  head ('where the survivors meet');
  names = {'5/7, bits wrong at 0.06', '171/133 at 3 dB'};
  codes = {small, seven};
  runs = {flipped(small, 1200), noisy(seven, 1200)};
  for i = 1:2
    words = decisions (codes{i}, runs{i});
    found = sort (arrayfun (@(t) merge (words, t, 150), 201:1200));
    show ([names{i} ': depth of the common state in 1000 ticks, smallest, median, largest'], ...
          listed ('%d', found([1 500 1000])));
    show ([names{i} ': ticks of 1000 with a common state within 5 m ticks'], sprintf ('%d', sum (found <= 5 * codes{i}.m)));
  end
end

function part_count (seven)
  head ('storage, activity and latency');
  depth = 64;
  m = 6;
  size1 = 2^m;
  show ('register exchange, 64 states, depth 64: flip-flops, multiplexers', listed ('%d', size1 * [depth - m, depth - m - 1]));
  show ('register exchange, 4 states, depth 5: flip-flops, multiplexers', listed ('%d', 4 * [3 2]));
  show ('traceback, 64 states, depth 64: bits of three banks, bits of the buffer', listed ('%d', [3 * depth * size1, depth]));
  show ('traceback, 64 states, depth 64: bits written and read in a tick', listed ('%d', size1 * [1 2]));
  show ('traceback, 64 states, depth 64: latency in ticks', sprintf ('%d', 4 * depth));
  held = size1 * (depth - m);
  show ('traceback bits over register exchange flip-flops', sprintf ('%.2f', (3 * depth * size1 + depth) / held));
  words = decisions (seven, noisy (seven, 1200));
  registers = zeros (size1, depth);
  changed = 0;
  for t = 1:1200
    new = exchanged (registers, words(t, :));
    if (t > 200)
      changed += sum ((new != registers)(:, m+1:end)(:));
    end
    registers = new;
  end
  show ('register exchange at 3 dB: flip-flops that change in a tick, mean over 1000 ticks', sprintf ('%.0f', changed / 1000));
  show ('the same as a share of all in percent', sprintf ('%.0f', changed / 10 / held));
  show ('K = 15, L = 170: bits of three banks, bytes, 4 L + K', listed ('%d', [3 * 170 * 2^14, 3 * 170 * 2^11, 4 * 170 + 15]));
end

% The word of a bank that block k writes or reads at a time of the block, both counted from 0.
function a = place_of (k, time, depth)
  a = time;
  if (mod (floor (k / 3), 2) == 1)
    a = depth - 1 - time;
  end
end

% A clocked model of the three banks. Column 1 of out holds a tick, counted from 0, and column 2 the bit.
function [out, reads, writes] = three_banks (words, best, depth)
  size1 = columns (words);
  banks = NaN (depth, size1, 3);
  buffer = NaN (1, depth);
  out = zeros (0, 2);
  reads = writes = 0;
  follow = decode = NaN;
  for t = 0:rows (words)-1
    block = floor (t / depth);
    place = t - block * depth;
    late = depth - 1 - place;
    bank = mod (block, 3) + 1;
    if (place == 0)
      decode = follow;
      if (t > 0)
        follow = best(t);
      end
    end
    if (block >= 1)
      bit = banks(place_of (block - 1, late, depth) + 1, follow + 1, mod (block - 1, 3) + 1);
      follow = mod (2 * follow + bit, size1);
      reads += 1;
    end
    spot = place;
    if (mod (block, 2) == 1)
      spot = late;
    end
    if (block >= 4)
      out(end+1, :) = [t, buffer(spot + 1)];
    end
    where = place_of (block, place, depth) + 1;
    if (block >= 3)
      assert (place_of (block - 3, late, depth) + 1 == where);
      buffer(spot + 1) = floor (2 * decode / size1);
      decode = mod (2 * decode + banks(where, decode + 1, bank), size1);
      reads += 1;
    end
    banks(where, :, bank) = words(t + 1, :);
    writes += 1;
  end
end

function part_banks (small, seven)
  head ('three banks');
  names = {'5/7, depth 5', '171/133, depth 64'};
  codes = {small, seven};
  runs = {flipped(small, 1200), noisy(seven, 1200)};
  depths = [5 64];
  for i = 1:2
    depth = depths(i);
    [words, best] = decisions (codes{i}, runs{i});
    [out, reads, writes] = three_banks (words, best, depth);
    good = 0;
    for r = 1:rows (out)
      old = out(r, 1) - 4 * depth;
      last = (floor (old / depth) + 2) * depth - 1;
      states = trace (words, last + 1, best(last + 1), last - old);
      good += out(r, 2) == floor (2 * states(end) / codes{i}.size);
    end
    show ([names{i} ': bits out of the three banks, equal to a trace of their own, 4 depths late'], ...
          sprintf ('%d %d', rows (out), good));
    show ([names{i} ': words read and written in 1200 ticks'], sprintf ('%d %d', reads, writes));
  end
  show ('depth 64: least and largest decision depth', listed ('%d', [64 127]));
end

% The weights of the two branches into each state when a pattern keeps column n of its bits.
function w = kept (c, pattern, n)
  column = pattern(:, mod (n, columns (pattern)) + 1);
  w = ones_in (bitand (c.pair, 2 * column(1) + column(2)));
end

% The least weight of a path that leaves the zero state and stays away, and the free distance.
function [least, free] = open_weights (c, ticks, pattern)
  least = Inf (1, ticks);
  free = Inf;
  for first = 0:columns (pattern)-1
    w = [0, Inf(1, c.size - 1)];
    for n = 1:ticks
      w = lighter (c, w, kept (c, pattern, first + n - 1));
      if (n > 1)
        free = min (free, w(1));
      end
      w(1) = Inf;
      least(n) = min (least(n), min (w));
    end
  end
end

function [streams, bad] = fails (c, ticks, wrong, deepest)
  rng = PyRandom (8701);
  bits = reshape (rng.getrandbits (1, 8 * ticks), ticks, 8)';
  places = zeros (1, 2 * ticks);
  for k = 1:wrong
    sets = nchoosek (1:2*ticks, k);
    more = zeros (rows (sets), 2 * ticks);
    for j = 1:k
      more(sub2ind (size (more), (1:rows (sets))', sets(:, j))) = 1;
    end
    places = [places; more];
  end
  got = message = [];
  for i = 1:8
    state = 0;
    sent = [];
    for bit = bits(i, :)
      pair = output (c.g1, c.g2, 4 * bit + state);
      sent = [sent, floor(pair / 2), mod(pair, 2)];
      state = floor ((4 * bit + state) / 2);
    end
    got = [got; 1 - 2 * mod(places + sent, 2)];
    message = [message; repmat(bits(i, :), rows (places), 1)];
  end
  streams = rows (got);
  metrics = repmat ([0 Inf Inf Inf], streams, 1);
  states = repmat (0:3, streams, 1);
  seen = false (streams, deepest + 1, 2);
  words = zeros (streams, 4, ticks);
  line = (1:streams)';
  for t = 1:ticks
    [metrics, words(:, :, t)] = tick (c, metrics, costs (got(:, 2*t-1:2*t)));
    [~, best] = min (metrics, [], 2);
    state = [best - 1, zeros(streams, 1)];
    for h = 0:min (t - 1, deepest)
      seen(:, h + 1, :) |= reshape ((state >= 2) != message(:, t - h), streams, 1, 2);
      table = words(:, :, t - h);
      state = mod (2 * state + [table(line + streams * state(:, 1)), table(line + streams * state(:, 2))], 4);
    end
  end
  bad = squeeze (sum (seen, 1));
end

function h = first_depth (weights, least)
  h = find (weights >= least, 1) - 1;
end

function n = ticks_needed (c)
  w = [0, Inf(1, c.size - 1)];
  goal = least_weights (c);
  n = 0;
  while (! isequal (w, goal))
    w = lighter (c, w, ones_in (c.pair));
    n += 1;
  end
end

function part_guarantee (small, seven)
  head ('a depth that is proved');
  all_bits = [1; 1];
  show ('5/7: a(1) to a(14)', listed ('%d', open_weights (small, 14, all_bits)));
  show ('171/133: a(1) to a(40)', listed ('%d', open_weights (seven, 40, all_bits)));
  codes = {small, seven};
  for i = 1:2
    c = codes{i};
    [weights, free] = open_weights (c, 80, all_bits);
    far = max (least_weights (c));
    show ([c.name ': free distance, largest least weight, ticks to reach all least weights'], ...
          sprintf ('%d %d %d', free, far, ticks_needed (c)));
    show ([c.name ': depth proved for the best state and for a fixed state'], ...
          sprintf ('%d %d', first_depth (weights, free), first_depth (weights, free + far)));
  end
  [streams, bad] = fails (small, 16, 2, 13);
  show ('5/7, 16 ticks, up to 2 errors: streams', sprintf ('%d', streams));
  show ('5/7: streams with a wrong bit at depths 0 to 13, best state', listed ('%d', bad(:, 1)));
  show ('5/7: streams with a wrong bit at depths 0 to 13, state 0', listed ('%d', bad(:, 2)));
  patterns = {'1/2', '1', '1'; '2/3', '10', '11'; '3/4', '101', '110'; '4/5', '1000', '1111'; ...
              '5/6', '10101', '11010'; '6/7', '100101', '111010'; '7/8', '1000101', '1111010'};
  for i = 1:rows (patterns)
    pattern = [patterns{i, 2}; patterns{i, 3}] - '0';
    [weights, free] = open_weights (seven, 300, pattern);
    show (['rate ' patterns{i, 1} ': free distance, depth proved, depth with a(h+1) above it, 2.5 m / (1 - R)'], ...
          sprintf ('%d %d %d %d', free, first_depth (weights, free), first_depth (weights, free + 1), ...
                   15 * (columns (pattern) + 1)));
  end
end

% The rows of a record as numbers, without its comment.
function R = read_counts (name)
  text = strsplit (strtrim (fileread (data_file (name))), "\n");
  text = text(cellfun (@(row) row(1) != '#', text));
  R = cell2mat (cellfun (@(row) sscanf (row, '%f')', text(:), 'UniformOutput', false));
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

function [lost, half] = losses (R, depth, i, level)
  whole = sortrows (R(R(:, 2) == 0, :), 1);
  short = sortrows (R(R(:, 2) == depth, :), 1);
  plain = [whole(:, 1), whole(:, 4) ./ whole(:, 3)];
  at = crossing (plain, level);
  lost = crossing ([short(:, 1), short(:, 4 + 3 * i) ./ short(:, 3)], level) - at;
  j = find (plain(:, 1) <= at, 1, 'last');
  slope = log (plain(j, 2) / plain(j+1, 2)) / (plain(j+1, 1) - plain(j, 1));
  half = 0;
  for x = [j, j + 1]
    n = whole(x, 3) / 1000;
    squares = short(x, 5 + 3 * i);
    ma = short(x, 4 + 3 * i) / n;
    mb = whole(x, 4) / n;
    cross1 = (squares + whole(x, 5) - short(x, 6 + 3 * i)) / 2 / n;
    spread = (squares / n - ma * ma) / (ma * ma) + (whole(x, 5) / n - mb * mb) / (mb * mb) ...
             - 2 * (cross1 - ma * mb) / (ma * mb);
    half = max (half, 1.96 * sqrt (max (0, spread) / n));
  end
  half /= slope;
end

function part_depth ()
  head ('error rate against depth');
  names = {'rate 1/2', 'rate 7/8'};
  files = {'depth.txt', 'seventh.txt'};
  points = [3 5];
  lists = {[20 30 40 50 60 64], [60 90 120 150 180 240]};
  starts = {'best state', 'state 0'};
  for f = 1:2
    R = read_counts (files{f});
    at = R(R(:, 1) == points(f), :);
    whole = at(at(:, 2) == 0, :);
    show ([names{f} ': bits at each point'], sprintf ('%d', whole(3)));
    n = whole(3) / 1000;
    half = 1.96 * sqrt ((whole(5) / n - (whole(4) / n)^2) / n) / 1000;
    show (sprintf ('%s, %.1f dB, whole decoder: wrong bits, error rate, half interval', names{f}, points(f)), ...
          sprintf ('%d %.2e %.1e', whole(4), whole(4) / whole(3), half));
    plain = R(R(:, 2) == 0, :);
    show ([names{f} ', whole decoder: dB at 1e-03'], sprintf ('%.2f', crossing ([plain(:, 1), plain(:, 4) ./ plain(:, 3)], 1e-3)));
    for depth = lists{f}
      r = at(at(:, 2) == depth, :);
      show (sprintf ('%s, %.1f dB, depth %d: error rates from the best state and from state 0', names{f}, points(f), depth), ...
            sprintf ('%.2e %.2e', r(4) / r(3), r(7) / r(3)));
      parts = {'-', '-'};
      for i = 0:1
        [lost, half] = losses (R, depth, i, 1e-3);
        if (! isnan (lost))
          parts{i+1} = sprintf ('%.3f %.3f', lost, half);
        end
      end
      show (sprintf ('%s, depth %d: loss in dB at 1e-03 and half interval, best state, state 0', names{f}, depth), ...
            strjoin (parts, ' '));
    end
    tried = unique (R(R(:, 2) > 0, 2))';
    for i = 0:1
      lost = arrayfun (@(d) losses (R, d, i, 1e-3), tried);
      show ([names{f} ', ' starts{i+1} ': least depth tried with a loss below 0.05 and 0.01 dB'], ...
            sprintf ('%d %d', tried(find (lost < 0.05, 1)), tried(find (lost < 0.01, 1))));
    end
    two = lists{f}([2 5]);
    apart = [at(at(:, 2) == two(1), 10), at(at(:, 2) == two(2), 10)];
    show (sprintf ('%s, %.1f dB: ticks in a million without a common state at depths %d and %d', names{f}, points(f), two), ...
          listed ('%.0f', 1e6 * apart / whole(3)));
  end
end

function s = extra (R, before, after)
  whole = R(R(:, 1) == -1, :);
  r = R(R(:, 1) == before & R(:, 2) == after, :);
  n = whole(3) / 1000;
  mean1 = (r(4) - whole(4)) / n;
  half = 1.96 * sqrt ((r(6) / n - mean1 * mean1) * n);
  s = sprintf ('%.1f %.1f', 100 * (r(4) - whole(4)) / whole(4), 100 * half / whole(4));
end

function part_window ()
  head ('blocks decoded side by side');
  R = read_counts ('window.txt');
  whole = R(R(:, 1) == -1, :);
  show ('3 dB, whole decoder: bits, wrong bits', sprintf ('%d %d', whole(3:4)));
  for size1 = [12 18 24 30 36 42 48]
    show (sprintf ('%d ticks before and after: extra wrong bits in percent, half interval', size1), extra (R, size1, size1));
  end
  for size1 = [18 24 30 36]
    show (sprintf ('%d ticks before, 60 after: extra percent, half interval', size1), extra (R, size1, 60));
    show (sprintf ('60 ticks before, %d after: extra percent, half interval', size1 + 6), extra (R, 60, size1 + 6));
  end
  wrong = @(a, b) R(R(:, 1) == a & R(:, 2) == b, 4) - whole(4);
  show ('24 ticks: extra wrong bits from the front alone, the back alone, both', ...
        sprintf ('%d %d %d', wrong (24, 60), wrong (60, 24), wrong (24, 24)));
  b = [64 256 1024];
  show ('efficiency in percent with 36 before and 42 after, blocks of 64, 256, 1024', listed ('%.0f', 100 * b ./ (b + 78)));
  b = [64 256];
  show ('decoders for one bit a clock with 36 before and 42 after, blocks of 64 and 256', listed ('%.2f', (b + 78) ./ b));
end

% The product of two matrices with the sum for the product and the minimum for the sum.
function c = times (a, b)
  c = zeros (rows (a), columns (b));
  for j = 1:columns (b)
    c(:, j) = min (a + b(:, j)', [], 2);
  end
end

% The matrix of one tick, row the state after it and column the state before it.
function M = matrix (c, cost)
  M = Inf (c.size);
  s = (1:c.size)';
  for d = 1:2
    M(sub2ind ([c.size c.size], s, c.before(:, d) + 1)) = cost(c.pair(:, d) + 1);
  end
end

function s = word (M)
  lines = cell (1, rows (M));
  for i = 1:rows (M)
    lines{i} = strrep (listed ('%d', M(i, :)), 'Inf', 'inf');
  end
  s = strjoin (lines, ' / ');
end

function n = ahead (m, k)
  size1 = 2^m;
  paths = 2;
  outside = chosen = 0;
  for i = 1:k-1
    outside += size1 * 2 * paths;
    if (2 * paths > size1)
      chosen += size1 * paths;
    end
    paths = min (2 * paths, size1);
  end
  n = [outside, chosen, size1 * paths, size1 * (paths - 1)];
end

function part_ahead (small)
  head ('several ticks in one loop');
  rng = PyRandom (8702);
  draws = rng.getrandbits (3, 14000)(:);
  draws = draws(draws < 6);
  draws(draws == 5) = Inf;
  same = 0;
  for i = 0:199
    three = reshape (draws(48*i+1:48*i+48), 4, 4, 3);
    [a, b, c] = deal (three(:, :, 1)', three(:, :, 2)', three(:, :, 3)');
    same += isequal (times (times (a, b), c), times (a, times (b, c)));
  end
  show ('random triples of 4 by 4 matrices of 200 with equal products', sprintf ('%d', same));
  first = matrix (small, costs (hard ({'10'})));
  second = matrix (small, costs (hard ({'01'})));
  show ('5/7: matrix of the pair 10, rows after, columns before', word (first));
  show ('5/7: matrix of the pair 01', word (second));
  show ('5/7: product, second tick on the left', word (times (second, first)));
  cost = costs (flipped (small, 240));
  good = 0;
  metrics = zeros (4, 1);
  single = zeros (1, 4);
  for t = 1:6:240
    product = matrix (small, cost(t, :));
    single = tick (small, single, cost(t, :));
    for i = t+1:t+5
      product = times (matrix (small, cost(i, :)), product);
      single = tick (small, single, cost(i, :));
    end
    metrics = times (product, metrics);
    good += isequal (metrics', single);
  end
  show ('5/7: steps of six ticks of 40 with the metrics of six single ticks', sprintf ('%d', good));
  for k = [1 2 3 6 12]
    n = ahead (6, k);
    show (sprintf ('64 states, %d ticks at once: additions and comparisons outside, in the loop, additions a tick, levels', k), ...
          sprintf ('%d %d %d %d %.0f %d', n, (n(1) + n(3)) / k, min (k, 6)));
  end
  n = ahead (6, 6);
  show ('64 states, 6 ticks at once: additions a tick over those of one tick at a time', sprintf ('%.1f', (n(1) + n(3)) / 6 / 128));
end

function flag = step (flag, a, b)
  flag = max (-2, min (2, 2 * flag + a - b));
end

function d = chosen_digit (flag, a, b)
  d = min (a, b);
  d(flag < 0) = a(flag < 0);
  d(flag > 0) = b(flag > 0);
end

% The digits of the smaller number in each pair of rows, and the flags after each digit.
function [digits, flags] = smaller (a, b)
  digits = flags = zeros (size (a));
  flag = zeros (rows (a), 1);
  for i = 1:columns (a)
    digits(:, i) = chosen_digit (flag, a(:, i), b(:, i));
    flag = step (flag, a(:, i), b(:, i));
    flags(:, i) = flag;
  end
end

function v = value (digits)
  v = digits * 2 .^ (columns (digits)-1:-1:0)';
end

function [made, carry] = plus1 (digits, cost)
  w = columns (digits);
  sums = [digits + mod(floor (cost ./ 2 .^ (w-1:-1:0)), 2), zeros(rows (digits), 1)];
  made = mod (sums(:, 1:w), 2) + floor (sums(:, 2:end) / 2);
  carry = floor (sums(:, 1) / 2);
end

% The metrics by digits, digit p of tick n made at clock 2 n + p from digits of earlier clocks.
function [found, chosen, last] = pipelined (c, values, w)
  ticks = rows (values);
  done = zeros (c.size, w + 1, ticks + 1);
  made = -Inf (w + 1, ticks + 1);
  flags = zeros (c.size, w + 1, ticks);
  flagged = -Inf (w + 1, ticks);
  cost = costs (values);
  [p, n] = ndgrid (0:w-1, 0:ticks-1);
  cells = sortrows ([2 * n(:) + p(:), n(:), p(:)]);
  for r = 1:rows (cells)
    clock = cells(r, 1);
    n = cells(r, 2) + 1;
    p = cells(r, 3) + 1;
    assert (made(p, n) < clock && made(p + 1, n) < clock && flagged(p, n) < clock);
    pair = zeros (c.size, 2);
    for d = 1:2
      price = cost(n, c.pair(:, d) + 1)';
      high = done(c.before(:, d) + 1, p, n) + mod (floor (price / 2^(w - p)), 2);
      low = zeros (c.size, 1);
      if (p < w)
        low = done(c.before(:, d) + 1, p + 1, n) + mod (floor (price / 2^(w - p - 1)), 2);
      end
      assert (p > 1 || all (high < 2));
      pair(:, d) = mod (high, 2) + floor (low / 2);
    end
    done(:, p, n + 1) = chosen_digit (flags(:, p, n), pair(:, 1), pair(:, 2));
    made(p, n + 1) = clock;
    flags(:, p + 1, n) = step (flags(:, p, n), pair(:, 1), pair(:, 2));
    flagged(p + 1, n) = clock;
  end
  found = chosen = zeros (ticks, c.size);
  for n = 1:ticks
    found(n, :) = value (done(:, 1:w, n + 1))';
    chosen(n, :) = flags(:, w + 1, n)' > 0;
  end
  last = cells(end, 1);
end

function part_digits (small)
  head ('registers inside the addition and the comparison');
  a = [1 0 2 1];
  b = [0 2 2 2];
  [digits, flags] = smaller (a, b);
  show ('values of the digits 1021 and 0222', sprintf ('%d %d', value (a), value (b)));
  show ('digits of the smaller one, its value, flags, second one taken', ...
        sprintf ('%s %d %s %d', bits_of (digits), value (digits), listed ('%d', flags), flags(end) > 0));
  made = plus1 ([0 1 2 1], 3);
  show ('0121 and the binary number 0011: digits, value', sprintf ('%s %d', bits_of (made), value (made)));
  numbers = dec2base (0:80, 3, 4) - '0';
  [i, j] = ndgrid (1:81, 1:81);
  a = numbers(i(:), :);
  b = numbers(j(:), :);
  [digits, flags] = smaller (a, b);
  good = value (digits) == min (value (a), value (b)) & (flags(:, end) > 0) == (value (b) < value (a));
  narrow = true (rows (a), 1);
  for n = 1:4
    narrow &= value (digits(:, 1:n)) == min (value (a(:, 1:n)), value (b(:, 1:n)));
  end
  show ('pairs of numbers of 4 digits, right selections, right after every digit', ...
        sprintf ('%d %d %d', rows (a), sum (good), sum (narrow)));
  [i, cost] = ndgrid (1:81, 0:15);
  [made, carry] = plus1 (numbers(i(:), :), cost(:));
  show ('sums of a number of 4 digits and one of 4 bits, right sums', ...
        sprintf ('%d %d', numel (cost), sum (value (made) + 16 * carry == value (numbers(i(:), :)) + cost(:))));
  values = flipped (small, 40);
  [found, chosen, last] = pipelined (small, values, 8);
  cost = costs (values);
  metrics = zeros (1, 4);
  same = 0;
  for n = 1:40
    [metrics, dropped] = tick (small, metrics, cost(n, :));
    same += isequal (found(n, :), metrics) && isequal (chosen(n, :), double (dropped));
  end
  show ('5/7, 40 ticks with 8 digits: ticks with equal metrics and decisions, clocks', sprintf ('%d %d', same, last + 1));
end

function part_exercises (small, seven)
  head ('examples and exercises');
  words = decisions (small, hard ({'10', '01', '00', '10', '00', '11'}), 0);
  states = trace (words, 6, 2, 6);
  show ('states met by the traceback from 10', strjoin (cellstr (dec2bin (states, 2))', ' '));
  show ('bits read by it, last tick first', listed ('%d', floor (states(1:6) / 2)));
  show ('256 states, depth 80: register exchange flip-flops, bits of three banks', sprintf ('%d %d', 256 * (80 - 8), 3 * 80 * 256));
  show ('64 states, depth 120: bits of three banks, latency in ticks', sprintf ('%d %d', 3 * 120 * 64, 4 * 120));
  first = matrix (small, costs (hard ({'10'})));
  second = matrix (small, costs (hard ({'01'})));
  start = [0; 4; 3; 1];
  show ('metrics 0 4 3 1 after the pairs 10 and 01 by the product, tick by tick', ...
        [listed('%d', times (times (second, first), start)) ' / ' listed('%d', times (second, times (first, start)))]);
  [digits, flags] = smaller ([0 2 0 2], [0 1 2 1]);
  show ('0202 and 0121: digits of the smaller one, its value, flags, second one taken', ...
        sprintf ('%s %d %s %d', bits_of (digits), value (digits), listed ('%d', flags), flags(end) > 0));
  weights = open_weights (seven, 250, [1 0 1; 1 1 0]);
  show ('rate 3/4: a(38), a(39), 2 m', sprintf ('%d %d 12', weights(38:39)));
end

function v = entry (body, name)
  v = str2double (regexp (body, ['"' name '": (\d+)'], 'tokens', 'once'){1});
end

function part_circuits ()
  head ('circuits');
  parts = regexp (fileread (data_file ('survivor_gates.json')), '"([^"]+)": \{([^{}]*)\}', 'tokens');
  gates = containers.Map ();
  for i = 1:numel (parts)
    [name, body] = parts{i}{:};
    gates(name) = entry (body, 'two_input');
    fields = cellfun (@(f) entry (body, f), {'two_input', 'not', 'flip_flops', 'memory_bits', 'depth'});
    show ([name ': two-input gates, inverters, flip-flops, memory bits, levels'], listed ('%d', fields));
  end
  show ('depth 64: gates of register exchange over those of traceback', ...
        sprintf ('%.1f', gates('survivor_exchange M=6 DEPTH=64') / gates('survivor_traceback M=6 DEPTH=64 BANKS=memory')));
  bench = fileread (data_file ('bench.json'));
  body = regexp (bench, '"vectors": \{([^{}]*)\}', 'tokens', 'once'){1};
  clocks = regexp (body, '"\w+": (\d+)', 'tokens');
  show ('bench: clocks of the small, large and chain runs', strjoin (cellfun (@(x) x{1}, clocks, 'UniformOutput', false), ' '));
  wrong = regexp (bench, '"wrong_\w+": (\d+)', 'tokens');
  counts = regexp (bench, '"count": (\d+)', 'tokens');
  show ('bench: wrong outputs, faults planted, faults reported', ...
        sprintf ('%d %d %d', sum (cellfun (@(x) str2double (x{1}), wrong)), numel (counts), ...
                 sum (cellfun (@(x) str2double (x{1}) > 0, counts))));
end

function main ()
  global STATED USED
  read_stated ();
  small = code ('5/7', 5, 7, 2);
  seven = code ('171/133', base2dec ('171', 8), base2dec ('133', 8), 6);
  part_run (small);
  part_merge (small, seven);
  part_count (seven);
  part_banks (small, seven);
  part_guarantee (small, seven);
  part_depth ();
  part_window ();
  part_ahead (small);
  part_digits (small);
  part_exercises (small, seven);
  part_circuits ();
  unused = setdiff (keys (STATED), USED);
  if (! isempty (unused))
    printf ('stated but never computed: %s\n', strjoin (unused, ', '));
    exit (1);
  end
  printf ('All chapter 87 numbers reproduced.\n');
end

main ();
