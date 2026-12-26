% Recompute the numbers of chapter 99 of Error Correction Coding, "Project: A Max-Log-MAP SISO Decoder".
%
%   octave --no-window-system --norc --quiet octave/ch99_project_max_log_map_siso.m
%
% The Octave twin of python/ch99_project_max_log_map_siso.py. It prints the same lines, which
% tools/compare-routes.sh checks, and exits with 1 if a number differs from data/ch99/stated.txt.
% The records of the bench, of the synthesis and of the simulation are read from data/ch99/.
% It needs only core Octave 7 or later, with no pkg load and no Forge packages.
%
% Row s + 1 of a matrix of metrics belongs to state s, whose newest register bit is on top, and each
% column is a decoder of its own, so that many blocks are decoded at once. Column t + 1 of a block
% belongs to place t. A state that no path has reached holds FAR.

1;

function show (label, value)
  global STATED USED WRONG
  stated = 'nothing';
  if (isKey (STATED, label))
    stated = STATED(label);
  end
  USED{end+1} = label;
  if (strcmp (value, stated))
    printf ('%s: %s (chapter: %s) ok\n', label, value, stated);
  else
    printf ('%s: %s (chapter: %s) DIFFERS\n', label, value, stated);
    WRONG = true;
  end
end

function head (title)
  printf ('== %s\n', title);
end

function name = data_file (file)
  name = fullfile (fileparts (mfilename ('fullpath')), '..', 'data', 'ch99', file);
end

function read_stated ()
  global STATED
  STATED = containers.Map ();
  rows = strsplit (fileread (data_file ('stated.txt')), "\n");
  for i = 1:numel (rows)
    row = rows{i};
    if (! isempty (row) && row(1) != '#')
      at = rindex (row, ': ');
      STATED(row(1:at-1)) = row(at+2:end);
    end
  end
end

function record = read_record (file)
  record = jsondecode (fileread (data_file (file)), 'makeValidName', false);
end

function s = joined (values)
  s = strtrim (sprintf ('%d ', values));
end

function s = comma (value)
  s = sprintf ('%d', value);
  for at = numel (s) - 3 : -3 : 1
    s = [s(1:at) ',' s(at+1:end)];
  end
end

function s = commas (values)
  parts = arrayfun (@comma, values(:)', 'UniformOutput', false);
  s = strjoin (parts, ' ');
end

% --- the trellis ---------------------------------------------------------------------------------

function [n, z] = step (state, u)
  s1 = floor (state / 4);
  s2 = mod (floor (state / 2), 2);
  s3 = mod (state, 2);
  w = mod (u + s2 + s3, 2);
  n = 4 * w + floor (state / 2);
  z = mod (w + s1 + s3, 2);
end

function make_branches ()
  % branch 2 s + u + 1 leaves state s with message bit u. IN holds the two branches that enter each state
  global S U N Z IN OUT
  for s = 0:7
    for u = 0:1
      i = 2 * s + u + 1;
      S(i, 1) = s + 1;
      U(i, 1) = u;
      [n, z] = step (s, u);
      N(i, 1) = n + 1;
      Z(i, 1) = z;
    end
  end
  for n = 1:8
    IN(n, :) = find (N == n)';
    OUT(n, :) = find (S == n)';
  end
end

function new = forward (m, v, q)
  global S U Z IN
  path = @(i) m(S(i), :) + (1 - U(i)) .* v + (1 - Z(i)) .* q;
  new = max (path (IN(:, 1)), path (IN(:, 2)));
end

function new = backward (m, v, q)
  global N U Z OUT
  path = @(i) m(N(i), :) + (1 - U(i)) .* v + (1 - Z(i)) .* q;
  new = max (path (OUT(:, 1)), path (OUT(:, 2)));
end

function best = best_sums (alpha, beta, q)
  % row 1: the largest sum over the branches with message bit 0, row 2: over those with 1
  global S U N Z
  paths = alpha(S, :) + (1 - Z) .* q + beta(N, :);
  best = [max(paths(U == 0, :), [], 1); max(paths(U == 1, :), [], 1)];
end

function x = whole (alpha, beta, q)
  best = best_sums (alpha, beta, q);
  x = best(1, :) - best(2, :);
end

function e = scaled (x, top)
  e = sign (x) .* min (floor ((3 * abs (x) + 2) / 4), top);
end

function [parity, tail] = encode (message)
  state = 0;
  parity = tail = [];
  for u = message
    [state, z] = step (state, u);
    parity(end+1) = z;
  end
  for i = 1:3
    u = mod (floor (state / 2) + state, 2);
    [state, z] = step (state, u);
    tail(end+1) = u;
    parity(end+1) = z;
  end
end

% --- the example ---------------------------------------------------------------------------------

function hand (v, q)
  head ('A window of four places by hand');
  far = -99;
  message = [1 0 1 0];
  [parity, tail] = encode (message);
  show ('message with its tail inputs', joined ([message tail]));
  show ('parity bits', joined (parity));
  known = [0; far * ones(7, 1)];
  alpha = known;
  full = zeros (8, 8);
  full(:, 8) = known;
  cut = zeros (8, 5);
  for t = 1:7
    alpha(:, t+1) = forward (alpha(:, t), v(t), q(t));
  end
  for t = 7:-1:1
    full(:, t) = backward (full(:, t+1), v(t), q(t));
  end
  for t = 4:-1:1
    cut(:, t) = backward (cut(:, t+1), v(t), q(t));
  end
  for t = 0:3
    parts = cell (1, 8);
    for s = 1:8
      if (alpha(s, t+1) < far / 2)
        parts{s} = '-';
      else
        parts{s} = sprintf ('%d', alpha(s, t+1));
      end
    end
    show (sprintf ('forward metrics before place %d', t), strjoin (parts, ' '));
  end
  for t = 4:-1:1
    show (sprintf ('backward metrics behind place %d, from zeros', t - 1), joined (cut(:, t+1)));
  end
  show ('backward metrics in front of the second window', joined (full(:, 5)));
  names = {'zeros', 'the kept metrics'};
  betas = {cut, full};
  for i = 1:2
    beta = betas{i};
    show (sprintf ('place 3 from %s, best sums for 0 and 1', names{i}), joined (best_sums (alpha(:, 4), beta(:, 5), q(4))));
    x = whole (alpha(:, 1:4), beta(:, 2:5), q(1:4));
    show (sprintf ('extrinsic values from %s', names{i}), joined (x));
    show (sprintf ('sums with v from %s', names{i}), joined (x + v(1:4)));
    show (sprintf ('three quarters from %s', names{i}), joined (scaled (x, 7)));
  end
end

% --- the bounds ----------------------------------------------------------------------------------

function new = spread (f, V, Q, back)
  global S U N Z IN OUT
  if (back)
    price = f(N) + V * U + Q * Z;
    new = min (price(OUT), [], 2);
  else
    price = f(S) + V * U + Q * Z;
    new = min (price(IN), [], 2);
  end
end

function worst = needed_start (V, Q, steps)
  global S U N Z IN OUT
  worst = 0;
  for back = [false true]
    for free = 1:steps
      cost = [0; Inf(7, 1)];
      for t = steps:-1:1
        if (back)
          price = cost(S) + V * U + Q * Z;
        else
          price = cost(N) + V * U + Q * Z;
        end
        if (t == free)
          price(U == 1) = Inf;
        end
        if (back)
          cost = min (price(IN), [], 2);
        else
          cost = min (price(OUT), [], 2);
        end
      end
      worst = max (worst, max (cost));
    end
  end
end

function b = bounds (start, V, Q)
  global S U N Z
  f = g = [0; start * ones(7, 1)];
  fs = gs = zeros (8, 64);
  for i = 1:64
    fs(:, i) = f;
    gs(:, i) = g;
    f = spread (f, V, Q, false);
    g = spread (g, V, Q, true);
  end
  same = U == 0;
  a = max (fs, [], 2);
  c = max (gs, [], 2);
  b.sums = max (a(S(same)) + Q * Z(same) + c(N(same)));
  b.extrinsic = 0;
  other = ! same;
  for i = 1:64
    lightest = min (fs(S(other), i) + Q * Z(other) + gs(N(other), :), [], 1);
    b.extrinsic = max (b.extrinsic, max (lightest));
  end
  b.forward = max (a);
  b.backward = max (c);
  b.forward_step = a(2) + V + Q;
  b.backward_step = c(5) + V + Q;
  b.settled = [max(f) max(g)];
end

function out = outputs (v, q, start)
  % the extrinsic values of many blocks, one block to a row and one place to a column
  [count, length_] = size (v);
  known = [zeros(1, count); -start * ones(7, count)];
  alpha = cell (1, length_ + 1);
  alpha{1} = known;
  for t = 1:length_
    alpha{t+1} = forward (alpha{t}, v(:, t)', q(:, t)');
  end
  out = zeros (count, length_);
  beta = known;
  for t = length_:-1:1
    out(:, t) = whole (alpha{t}, beta, q(:, t)')';
    beta = backward (beta, v(:, t)', q(:, t)');
  end
end

function width ()
  head ('The width of the metrics and the start value');
  start = needed_start (127, 31, 40);
  show ('needed start value for 127 and 31', joined (start));
  same = false (1, 40);
  for n = 3:40
    same(n) = needed_start (127, 31, n) == start;
  end
  show ('places after which it no longer changes', joined (find (! same, 1, 'last') + 1));
  for s = [344 0]
    b = bounds (s, 127, 31);
    show (sprintf ('start %d, forward, backward, forward sums, backward sums, output sums, extrinsic', s), ...
          joined ([b.forward b.backward b.forward_step b.backward_step b.sums b.extrinsic]));
    show (sprintf ('start %d, settled forward and backward', s), joined (b.settled));
  end
  f = [0; 344 * ones(7, 1)];
  peaks = 344;
  for i = 1:8
    f = spread (f, 127, 31, false);
    peaks(end+1) = max (f);
  end
  show ('largest forward difference before places 0 to 8', joined (peaks));
  show ('largest differences that 10 and 11 bits hold', joined ([2^9 - 1, 2^10 - 1]));
  small = needed_start (7, 3, 40);
  b = bounds (small, 7, 3);
  show ('values of 4 and 3 bits, start value and largest difference', joined ([small b.sums]));

  % all 4^6 blocks of six places with values of size 1, one block to a row
  places = 6;
  count = 4 ^ places;
  digits = zeros (count, 2 * places);
  for i = 1:2*places
    digits(:, i) = mod (floor ((0:count-1)' / 2 ^ (i - 1)), 2);
  end
  v = 2 * digits(:, 1:places) - 1;
  q = 2 * digits(:, places+1:end) - 1;
  start = needed_start (1, 1, places);
  agree = 0;
  for back = [false true]
    m = [zeros(1, count); -start * ones(7, count)];
    f = [0; start * ones(7, 1)];
    for t = 1:places+1
      for d = 0:7
        partner = bitxor (0:7, d) + 1;
        agree += max (max (m - m(partner, :))) == f(d+1);
      end
      if (t <= places)
        if (back)
          m = backward (m, v(:, t)', q(:, t)');
        else
          m = forward (m, v(:, t)', q(:, t)');
        end
      end
      f = spread (f, 1, 1, back);
    end
  end
  right = outputs (v, q, 1000);
  changed = zeros (1, 2);
  for i = 0:1
    changed(i+1) = sum (any (outputs (v, q, start - i) != right, 2));
  end
  show ('blocks of six places with values of size 1', commas (count));
  show ('start value for them', joined (start));
  show ('largest differences equal to the bound, of', joined ([agree, 2 * 8 * (places + 1)]));
  show ('blocks changed by the start value and by one less', commas (changed));
end

% --- the clocks ----------------------------------------------------------------------------------

function x = decode_fresh (v, q, window, start)
  % the extrinsic values of one block whose windows start from zeros, and the last one from state 0
  many = numel (v);
  known = [0; -start * ones(7, 1)];
  alpha = known;
  for t = 1:many
    alpha(:, t+1) = forward (alpha(:, t), v(t), q(t));
  end
  for first = 1:window:many
    last = min (first + window - 1, many);
    if (last == many)
      beta = known;
    else
      beta = zeros (8, 1);
    end
    for t = last:-1:first
      x(t) = whole (alpha(:, t), beta, q(t));
      beta = backward (beta, v(t), q(t));
    end
  end
end

function [low, at, place, value] = small_run (v, q, window, start, top)
  % two blocks, the second with a gap of two clocks after its second place. NaN is a clock without a place
  offers = [0:6, 0:1, NaN, NaN, 2:6];
  results = scaled (decode_fresh (v, q, window, start), top);
  low = at = place = value = [];
  size_ = reading = waits = clock = 0;
  for t = offers
    if (! isnan (t))
      while (clock < waits)
        low(end+1) = clock;
        clock += 1;
      end
      size_ += 1;
      if (t == 6 || size_ == window)
        first = max (clock + 1, reading);
        reading = first + size_;
        waits = first;
        at = [at, first + 5 + (0:size_-1)];
        places = t:-1:t-size_+1;
        place = [place, places];
        value = [value, results(places + 1)];
        size_ = 0;
      end
    end
    clock += 1;
  end
  low = [low, clock:waits-1];
end

function clocks (v, q)
  head ('The clocks');
  [low, at, place, value] = small_run (v, q, 4, 24, 7);
  show ('small unit, clocks with ready low', joined (low));
  show ('small unit, clocks with a value', joined (at));
  show ('small unit, places of the values', joined (place));
  show ('small unit, values', joined (value));
  latency = read_record ('bench.json').latency;
  names = fieldnames (latency);
  for i = 1:numel (names)
    show (sprintf ('k = %s, clocks to the first and the last value', comma (str2double (names{i}))), ...
          commas (latency.(names{i})));
  end
  show ('k = 1,024, clocks between back-to-back blocks', commas (32 * ceil (1027 / 32)));
  for k = [1024 6144]
    show (sprintf ('k = %s, clocks of 16 half iterations one after the other, message bits for each clock', comma (k)), ...
          sprintf ('%s %.4f', comma (16 * (k + 40)), k / (16 * (k + 40))));
  end
  show ('k = 40, message bits for each clock', sprintf ('%.5f', 40 / (16 * 80)));
end

% --- the records ---------------------------------------------------------------------------------

function bench ()
  head ('The bench');
  record = read_record ('bench.json');
  names = fieldnames (record.streams);
  total = values = 0;
  for i = 1:numel (names)
    counts = record.streams.(names{i});
    keys_ = fieldnames (counts);
    for j = 1:numel (keys_)
      show (sprintf ('%s, %s', names{i}, keys_{j}), commas (counts.(keys_{j})));
    end
    total += counts.clocks;
    values += counts.values;
  end
  show ('clocks and values in all', commas ([total values]));
  show ('disagreements of the circuit', joined (sum (cell2mat (struct2cell (record.totals)))));
  faults = record.faults;
  streams = {'small', 'large', 'link'};
  reported = zeros (numel (faults), 3);
  for i = 1:numel (faults)
    for j = 1:3
      reported(i, j) = faults(i).([streams{j} '_times']) + faults(i).([streams{j} '_values']);
    end
    show (faults(i).fault, commas (reported(i, :)));
  end
  show ('faults and faults caught', joined ([numel(faults), sum([faults.caught])]));
  show ('faults caught in each stream', joined (sum (reported > 0, 1)));
end

function r = netlist_row (d)
  r = [d.two_input, d.not, d.flip_flops, sum(d.memory_bits)];
end

function gates ()
  head ('The netlists');
  designs = read_record ('gates.json').designs;
  names = fieldnames (designs);
  for i = 1:numel (names)
    d = designs.(names{i});
    show ([names{i} ', gates, inverters, flip-flops, memory bits, levels'], commas ([netlist_row(d), d.depth]));
  end
  unit = netlist_row (designs.siso_unit);
  one = netlist_row (designs.metric_step);
  value = netlist_row (designs.extrinsic_value);
  wide = netlist_row (designs.('siso_unit W=12'));
  rest = unit - 2 * one - value;
  show ('remainder, gates, inverters, flip-flops, memory bits', commas (rest));
  show ('shares of the two steps, the output and the rest', ...
        strtrim (sprintf ('%.1f%% ', 100 * [2 * one(1), value(1), rest(1)] / unit(1))));
  show ('levels of the forward and the backward loop', ...
        joined ([designs.siso_unit.alpha_q_loop, designs.siso_unit.beta_q_loop]));
  show ('bits of the window bank and of the kept metrics', commas (designs.siso_unit.memory_bits));
  show ('one bit more, added gates, their share and added memory bits', ...
        sprintf ('%d %.1f%% %s', wide(1) - unit(1), 100 * (wide(1) - unit(1)) / unit(1), comma (wide(4) - unit(4))));
  show ('forward metrics of a whole block of 6,147 places, bits', commas (6147 * 88));
end

function points = errors ()
  % the columns k, dB, the wrong blocks of the three decoders, both and the blocks
  points = [];
  rows = strsplit (strtrim (fileread (data_file ('errors.txt'))), "\n");
  for i = 1:numel (rows)
    if (rows{i}(1) != '#')
      r = sscanf (rows{i}, '%f')';
      points(end+1, :) = r([1 2 4 6 8 9 10]);
    end
  end
end

function w = half_width (wrong, blocks)
  p = wrong / blocks;
  w = 1.96 * sqrt (p * (1 - p) / blocks);
end

function [where, variance] = crossing (points, d, target)
  rates = points(:, 2 + d) ./ points(:, 7);
  logs = log10 (rates);
  goal = log10 (target);
  i = find (logs(1:end-1) >= goal & goal > logs(2:end), 1);
  gap = points(i+1, 2) - points(i, 2);
  drop = logs(i) - logs(i+1);
  where = points(i, 2) + gap * (logs(i) - goal) / drop;
  slopes = gap * [goal - logs(i+1); logs(i) - goal] / drop ^ 2;
  p = rates(i:i+1);
  variance = sum (slopes .^ 2 .* (1 - p) ./ p ./ points(i:i+1, 7) / log (10) ^ 2);
end

function simulation ()
  head ('The simulation');
  points = errors ();
  show ('blocks sent', commas (sum (points(:, 7))));
  for i = 1:rows (points)
    p = points(i, :);
    label = sprintf ('k = %s, %.1f dB', comma (p(1)), p(2));
    show ([label ', blocks and wrong blocks of the three decoders'], commas (p([7 3 4 5])));
    parts = cell (1, 3);
    for d = 1:3
      parts{d} = sprintf ('%.3f+-%.3f', 100 * p(2+d) / p(7), 100 * half_width (p(2+d), p(7)));
    end
    show ([label ', rates of the three decoders in percent'], strjoin (parts, ' '));
  end
  show ('k = 1,024, 1.0 dB, blocks wrong in floating point and in the unit', commas (points(4, 6)));
  names = {'rounding', 'the windows', 'both'};
  pairs = [1 2; 2 3; 1 3];
  for c = [1024 6144; 0.01 0.1]
    k = comma (c(1));
    chosen = points(points(:, 1) == c(1), :);
    for d = 1:3
      [where(d), variance(d)] = crossing (chosen, d, c(2));
    end
    show (sprintf ('k = %s, dB at a rate of %g', k, c(2)), strtrim (sprintf ('%.3f ', where)));
    for i = 1:3
      a = pairs(i, 1);
      b = pairs(i, 2);
      show (sprintf ('k = %s, dB lost by %s', k, names{i}), ...
            sprintf ('%.3f +- %.3f', where(b) - where(a), 1.96 * sqrt (variance(a) + variance(b))));
    end
  end
end

function examples ()
  head ('Worked examples and exercises');
  start = needed_start (63, 15, 40);
  show ('values of 7 and 5 bits, start value, output sums', joined ([start, bounds(start, 63, 15).sums]));
  show ('three quarters of 2, 6, -6, 170', joined (scaled ([2 6 -6 170], 127)));
  show ('300 minus -500 in 10 bits', joined (mod (300 + 500 + 512, 1024) - 512));
  n = 67;
  show ('k = 64, clocks for a block alone and between blocks', joined ([n + 32 + 5, 32 * ceil(n / 32)]));
  show ('k = 64, clocks with ready low', joined (32 * ceil (n / 32) - n));
  show ('windows of 16, bank, kept entries, kept bits', commas ([16 * 115, 2 * 384, 2 * 384 * 88]));
  show ('windows of 64, bank, kept entries, kept bits', commas ([64 * 115, 2 * 96, 2 * 96 * 88]));
  show ('windows of 64, clocks for k = 1,024', commas (1027 + 64 + 5));
end

global STATED USED WRONG
USED = {};
WRONG = false;
read_stated ();
make_branches ();
v = [-3 3 -3 -3 2 -2 -1];
q = [-2 -1 1 2 -1 3 -1];
hand (v, q);
width ();
clocks (v, q);
bench ();
gates ();
simulation ();
examples ();
missing = setdiff (keys (STATED), USED);
if (! isempty (missing))
  printf ("stated but never computed:\n");
  printf ('%s\n', missing{:});
end
if (WRONG || ! isempty (missing))
  exit (1);
end
printf ("All chapter 99 numbers reproduced.\n");
