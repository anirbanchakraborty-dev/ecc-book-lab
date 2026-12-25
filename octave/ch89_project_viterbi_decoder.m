% Recompute the numbers of chapter 89 of Error Correction Coding, "Project: A Viterbi Decoder".
%
%   octave --no-window-system --norc --quiet octave/ch89_project_viterbi_decoder.m
%
% The Octave twin of python/ch89_project_viterbi_decoder.py. It prints the same lines, which
% tools/compare-routes.sh checks, and exits with 1 if a number differs from data/ch89/stated.txt.
% It needs only core Octave 7 or later, with no pkg load and no Forge packages.
%
% Row w + 1 of a table of labels holds the two code bits for the contents w of the encoder. Column s + 1
% belongs to state s, and row t + 1 to tick t. A metric that no path has reached is NaN.

1;
addpath (fullfile (fileparts (mfilename ('fullpath')), 'common'));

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
    WRONG = WRONG + 1;
  end
end

function head (title)
  printf ('== %s\n', title);
end

function name = data_file (name)
  name = fullfile (fileparts (mfilename ('fullpath')), '..', 'data', 'ch89', name);
end

function read_stated ()
  global STATED USED WRONG
  STATED = containers.Map ();
  USED = {};
  WRONG = 0;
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

function s = joined (v)
  s = strtrim (sprintf ('%d ', v));
end

function s = comma (n)
  s = sprintf ('%d', n);
  for k = numel (s) - 3:-3:1
    s = [s(1:k) ',' s(k+1:end)];
  end
end

function s = commas (v)
  s = strjoin (arrayfun (@comma, v, 'UniformOutput', false), ' ');
end

function s = states_text (states, m)
  s = strjoin (cellstr (dec2bin (states, m)).', ' ');
end

function table = labels (m, generators)
  w = (0:2 ^ (m + 1) - 1).';
  table = zeros (numel (w), 2);
  for i = 1:2
    table(:, i) = mod (sum (dec2bin (bitand (w, generators(i)), m + 1) == '1', 2), 2);
  end
end

% One row for each pair, one column for each contents of the encoder.
function p = prices (table, pairs)
  p = max (0, pairs(:, 1) * (2 * table(:, 1) - 1).') + max (0, pairs(:, 2) * (2 * table(:, 2) - 1).');
end

function [trace, words, widest] = forward (table, m, pairs)
  size_ = 2 ^ m;
  s = 0:size_ - 1;
  p = mod (2 * s, size_);
  metrics = [0, NaN(1, size_ - 1)];
  n = rows (pairs);
  trace = zeros (n, size_);
  words = zeros (n, size_);
  widest = 0;
  cost = prices (table, pairs);
  for t = 1:n
    a = metrics(p + 1) + cost(t, 2 * s + 1);
    b = metrics(p + 2) + cost(t, 2 * s + 2);
    widest = max ([widest, abs(b - a)]);
    drop = b < a;
    metrics = a;
    metrics(drop) = b(drop);
    trace(t, :) = metrics;
    words(t, :) = drop;
  end
end

% The states of the walk from the end of tick start to the beginning of tick stop.
function states = back (words, m, start, state, stop)
  states = zeros (1, start - stop + 2);
  states(1) = state;
  k = 1;
  for t = start:-1:stop
    d = 0;
    if (t < rows (words))
      d = words(t + 1, state + 1);
    end
    state = mod (2 * state, 2 ^ m) + d;
    k = k + 1;
    states(k) = state;
  end
end

function hand (four)
  head ('One block of the code 5/7 by hand');
  soft = [-0.9 -1.1 -0.2 -1.3 0.8 -0.1 -1.2 -0.3 -0.7 1.0 -1.1 -0.8];
  levels = max (-3, min (3, round (soft / 0.45)));
  show ('levels of the twelve values', joined (levels));
  pairs = reshape (levels, 2, 6).';
  [trace, words, widest] = forward (four, 2, pairs);
  for t = 1:6
    shown = cell (1, 4);
    for s = 1:4
      shown{s} = sprintf ('%d', trace(t, s));
      if (isnan (trace(t, s)))
        shown{s} = '-';
      end
    end
    show (sprintf ('tick %d, metrics and decisions of states 00 01 10 11', t - 1), ...
          [strjoin(shown, ' ') ' | ' joined(words(t, :))]);
  end
  show ('widest difference compared', joined (widest));
  states = back (words, 2, 5, 0, 0);
  show ('states from the end back to the start', states_text (states, 2));
  show ('message with its two zeros', sprintf ('%d', floor (states(end-1:-1:1) / 2)));
  show ('states of the trace from tick 9', states_text (back (words, 2, 9, 0, 0), 2));
end

function specification (four, sixtyfour)
  head ('The specification');
  names = {'5/7 with 3 bits', '171/133 with 4 bits'};
  tables = {four, sixtyfour};
  tops = [3 7];
  for i = 1:2
    table = tables{i};
    m = log2 (rows (table)) - 1;
    weight = sum (sum (table(2 .^ (0:m) + 1, :)));
    bound = tops(i) * weight;
    width = 1;
    while (2 ^ (width - 1) - 1 < bound)
      width = width + 1;
    end
    show ([names{i} ', weight of one impulse, bound and least width'], joined ([weight bound width]));
  end
  show ('largest differences that 7 and 8 bits hold', joined ([2^6-1, 2^7-1]));
  depth = 64;
  show ('survivor memory bits', joined (3 * depth * 64));
  show ('marks memory bits', joined (4 * depth * 2));
  show ('all memory bits', joined (3 * depth * 64 + 4 * depth * 2));
  show ('shortest and longest walk back in ticks', joined ([2*depth-1-(depth-1), 2*depth-1]));
  show ('latency in clocks', joined (4 * depth + 3));
  show ('padding ticks after the last pair', joined (4 * depth + 1));
  show ('longest block that is always decoded exactly', joined (depth + 1));
  show ('clocks from the first pair of 1,006 to the last bit', joined (1005 + 4 * depth + 3));
  show ('share of message bits in a block of 1,006 pairs', sprintf ('%.2f%%', 100 * 1000 / 1006));
end

function difference (four)
  head ('The bound on the difference, tried on every sequence of extreme values');
  found = zeros (1, 6);
  for ticks = 1:6
    for k = 0:4 ^ ticks - 1
      signs = 6 * bitand (floor (k ./ 2 .^ (0:2 * ticks - 1)), 1) - 3;
      [~, ~, widest] = forward (four, 2, reshape (signs, 2, ticks).');
      found(ticks) = max (found(ticks), widest);
    end
  end
  show ('5/7, widest difference after 1 to 6 ticks', joined (found));
end

function bits = decoded (words, m, first, depth)
  n = rows (words);
  bits = zeros (1, n);
  t = 0;
  while (t < n)
    group = floor ((first + t) / depth);
    limit = min ((group + 1) * depth - first, n);
    start = (group + 2) * depth - 1 - first;
    states = back (words, m, start, 0, t);
    k = t:limit - 1;
    bits(k + 1) = floor (states(start - k + 1) / 2 ^ (m - 1));
    t = limit;
  end
end

% The cost of each row of messages that ends with two zeros.
function cost = cost_of (bits, price)
  cost = zeros (rows (bits), 1);
  state = cost;
  for t = 1:columns (bits)
    contents = 4 * bits(:, t) + state;
    cost = cost + price(t, contents + 1).';
    state = floor (contents / 2);
  end
end

function ends (four)
  head ('Blocks of the code 5/7 against a search of every message, groups of 5 ticks');
  rng = PyRandom (89);
  tried = [0 0];
  missed = [0 0];
  for size_ = 3:10
    all = [mod(floor ((0:2 ^ (size_ - 2) - 1).' ./ 2 .^ (0:size_ - 3)), 2), zeros(2 ^ (size_ - 2), 2)];
    kind = 1 + (size_ > 6);
    for first = 0:4
      for r = 1:30
        pairs = zeros (size_, 2);
        for i = 1:size_
          pairs(i, 1) = rng.randbelow (7) - 3;
          pairs(i, 2) = rng.randbelow (7) - 3;
        end
        [trace, words, ~] = forward (four, 2, pairs);
        price = prices (four, pairs);
        best = min (cost_of (all, price));
        if (trace(end, 1) != best)
          printf ('the metric of state 0 is not the smallest cost\n');
          exit (1);
        end
        tried(kind) = tried(kind) + 1;
        bits = decoded (words, 2, first, 5);
        missed(kind) = missed(kind) + (any (bits(end-1:end)) || cost_of (bits, price) != best);
      end
    end
  end
  show ('blocks of 3 to 6 pairs, tried and not decoded to a best path', joined ([tried(1) missed(1)]));
  show ('blocks of 7 to 10 pairs, tried and not decoded to a best path', joined ([tried(2) missed(2)]));
end

function table = control (valid, last, m, depth)
  age = 0;
  owed = 0;
  real_ = [0 0];
  pads = [0 0];
  table = zeros (numel (valid), 8);
  for i = 1:numel (valid)
    v = valid(i);
    e = last(i);
    pad = ! v && age == 0 && owed > 0;
    table(i, :) = [v, e, age, owed, pad, real_(2), pads(2), real_(2) || pads(2)];
    real_ = [v, real_(1)];
    pads = [pad, pads(1)];
    if (v)
      if (e)
        age = 0;
        owed = 4 * depth + 1;
      else
        age = min (m, age + 1);
      end
    elseif (pad)
      owed = owed - 1;
    end
  end
end

function clocks ()
  head ('The control of the small decoder, clock by clock');
  table = control ([1 1 0 1 1 1 1 1 0 0 0 0 0], [0 0 0 0 1 0 0 1 0 0 0 0 0], 2, 5);
  names = {'valid', 'last', 'age', 'owed', 'pad', 'real_tick', 'pad_2', 'tick'};
  for i = 1:8
    show (names{i}, joined (table(:, i)));
  end
  head ('The latency from the control');
  n = 1006;
  table = control ([ones(1, n), zeros(1, 300)], [zeros(1, n - 1), 1, zeros(1, 300)], 6, 64);
  ticks = find (table(:, 8)).' - 1;
  show ('edges from a pair to its bit, over a block of 1,006 pairs', joined (unique (ticks((0:n-1) + 258) - (0:n-1))));
  show ('ticks of padding that the block receives', joined (numel (ticks) - n));
end

function bench ()
  head ('The bench');
  record = jsondecode (fileread (data_file ('bench.json')));
  names = fieldnames (record.streams);
  total = 0;
  for i = 1:numel (names)
    counts = record.streams.(names{i});
    keys = fieldnames (counts);
    for k = 1:numel (keys)
      show ([names{i} ', ' keys{k}], comma (counts.(keys{k})));
    end
    total = total + counts.clocks;
  end
  show ('clocks in all', comma (total));
  show ('disagreements of the circuit', joined (sum (cell2mat (struct2cell (record.totals)))));
  kinds = {};
  numbers = [];
  caught = 0;
  for i = 1:numel (record.faults)
    row = record.faults(i);
    seen = row.(row.seen_in);
    show (sprintf ('%s fault, %s', row.kind, row.fault), [strsplit(row.seen_in, '_'){2} ' ' comma(seen)]);
    caught = caught + (seen > 0);
    k = find (strcmp (kinds, row.kind));
    if (isempty (k))
      kinds{end+1} = row.kind;
      numbers(end+1) = 1;
    else
      numbers(k) = numbers(k) + 1;
    end
  end
  show ('faults and faults caught', joined ([numel(record.faults) caught]));
  parts = cellfun (@(name, n) sprintf ('%s %d', name, n), kinds, num2cell (numbers), 'UniformOutput', false);
  show ('faults by kind', strjoin (parts, ', '));
end

function row = design (designs, start)
  names = fieldnames (designs);
  row = designs.(names{find (strncmp (names, start, numel (start)), 1)});
end

function gates ()
  head ('The netlists');
  designs = jsondecode (fileread (data_file ('decoder_gates.json')), 'makeValidName', false).designs;
  names = fieldnames (designs);
  four = @(d) [d.two_input, d.not, d.flip_flops, d.memory_bits];
  for i = 1:numel (names)
    d = designs.(names{i});
    show ([names{i} ', gates, inverters, flip-flops, memory bits, levels'], commas ([four(d), d.depth]));
  end
  whole = designs.viterbi_decoder;
  array = design (designs, 'path_metrics_block');
  older = design (designs, 'path_metrics2');
  branch = design (designs, 'branch_metrics');
  memory = design (designs, 'survivor_traceback');
  rest = four (whole) - four (array) - four (memory);
  show ('remainder with control and marks, gates, inverters, flip-flops, memory bits', commas (rest));
  units = array.two_input - branch.two_input;
  show ('the 64 units with their control, gates and share', ...
        sprintf ('%s %.1f%%', comma (units), 100 * units / whole.two_input));
  parts = [branch.two_input, array.two_input, memory.two_input, rest(1)];
  show ('shares of branch metrics, block array, survivor memory, rest', ...
        strtrim (sprintf ('%.1f%% ', 100 * parts / whole.two_input)));
  show ('gates and levels that the known start adds', ...
        joined ([array.two_input - older.two_input, array.depth - older.depth]));
  show ('added gates for each state', sprintf ('%.1f', (array.two_input - older.two_input) / 64));
  show ('flip-flops that hold metrics', joined (whole.metric_registers));
  show ('levels of the loop of the metrics', joined (whole.loop));
end

% One row for each point: dB, messages, four counts for each of the three decoders, three squared differences.
function table = rates ()
  table = [];
  lines = strsplit (fileread (data_file ('rates.txt')), "\n");
  for i = 1:numel (lines)
    if (! isempty (lines{i}) && lines{i}(1) != '#')
      table(end+1, :) = sscanf (lines{i}, '%f').';
    end
  end
end

function [value, half] = rate (row, d)
  n = row(2);
  mean_ = row(4 * d) / n;
  value = mean_ / 1000;
  half = 1.96 * sqrt ((row(4 * d + 2) / n - mean_ * mean_) / n) / 1000;
end

% Eb/N0 at the target rate on straight lines through the logarithms, and its slope at every point.
function [where, slope] = crossing (table, d, target)
  logs = arrayfun (@(i) log10 (rate (table(i, :), d)), 1:rows (table));
  goal = log10 (target);
  i = find (logs(1:end-1) >= goal & goal > logs(2:end), 1);
  step = table(i + 1, 1) - table(i, 1);
  drop = logs(i) - logs(i + 1);
  where = table(i, 1) + step * (logs(i) - goal) / drop;
  slope = zeros (1, rows (table));
  slope(i) = step * (goal - logs(i + 1)) / drop ^ 2;
  slope(i + 1) = step * (logs(i) - goal) / drop ^ 2;
end

function [value, half] = loss (table, a, b, squares, target)
  [xa, ga] = crossing (table, a, target);
  [xb, gb] = crossing (table, b, target);
  variance = 0;
  for i = find (ga | gb)
    row = table(i, :);
    n = row(2);
    ma = row(4 * a) / n;
    mb = row(4 * b) / n;
    both = (row(4 * a + 2) + row(4 * b + 2) - row(squares)) / 2 / n;
    va = row(4 * a + 2) / n / ma ^ 2 - 1;
    vb = row(4 * b + 2) / n / mb ^ 2 - 1;
    c = both / ma / mb - 1;
    variance = variance + (ga(i) ^ 2 * va + gb(i) ^ 2 * vb - 2 * ga(i) * gb(i) * c) / n;
  end
  value = xb - xa;
  half = 1.96 * sqrt (variance) / log (10);
end

function simulation ()
  head ('The simulation');
  table = rates ();
  names = {'unrounded', 'rounded', 'circuit'};
  show ('messages and message bits', commas (sum (table(:, 2)) * [1 1000]));
  for i = 1:rows (table)
    row = table(i, :);
    for d = 1:3
      [value, half] = rate (row, d);
      power = floor (log10 (value));
      scale = 10 ^ power;
      show (sprintf ('%g dB, %s, rate, wrong bits, events, wrong messages', row(1), names{d}), ...
            sprintf ('(%.2f +- %.2f)e%d %s', value / scale, half / scale, power, commas (row(4 * d + [0 1 -1]))));
    end
  end
  for i = 1:rows (table)
    row = table(i, :);
    more = row(12) - row(8);
    half = 1.96 * sqrt (row(16) - more * more / row(2));
    show (sprintf ('%g dB, more wrong bits of the circuit than of the rounded decoder', row(1)), ...
          sprintf ('%s (%.2f +- %.2f)%%', comma (more), 100 * more / row(8), 100 * half / row(8)));
  end
  row = table(3, :);
  show ('3 dB, wrong bits of the rounded decoder over the unrounded one', sprintf ('%.3f', row(8) / row(4)));
  show ('3 dB, wrong bits in one error event of the circuit', sprintf ('%.2f', row(12) / row(13)));
  targets = [1e-3 1e-4];
  causes = {'rounding', 'the short trace', 'both'};
  who = [1 2 15; 2 3 16; 1 3 17];
  for target = targets
    where = arrayfun (@(d) crossing (table, d, target), 1:3);
    show (sprintf ('dB at %g, unrounded, rounded, circuit', target), strtrim (sprintf ('%.3f ', where)));
    for k = 1:3
      [value, half] = loss (table, who(k, 1), who(k, 2), who(k, 3), target);
      show (sprintf ('dB lost at %g by %s', target, causes{k}), sprintf ('%.4f +- %.4f', value, half));
    end
  end
end

function depth ()
  head ('Wrong bits by the length of the walk, at 3 dB');
  lines = strsplit (fileread (data_file ('places.txt')), "\n");
  lines = lines(! cellfun (@(s) isempty (s) || s(1) == '#', lines));
  full = sscanf (lines{1}, '%d').';
  circuit = sscanf (lines{2}, '%d').';
  message = sscanf (lines{3}, '%d').';
  extra = circuit - full;
  show ('wrong bits counted and extra bits of the circuit', commas ([sum(circuit) sum(extra)]));
  walks = 127 - (0:63);
  show ('longest walk with a difference between the counts', joined (max (walks(extra != 0))));
  bounds = [64 71; 72 79; 80 95; 96 127];
  for b = bounds.'
    chosen = walks >= b(1) & walks <= b(2);
    more = sum (extra(chosen));
    show (sprintf ('walks of %d to %d ticks, extra bits and their share', b(1), b(2)), ...
          sprintf ('%s %.2f%%', comma (more), 100 * more / sum (full(chosen))));
  end
  show ('walk of 64 ticks, wrong bits of the rounded decoder and the circuit', commas ([full(64) circuit(64)]));
  show ('wrong bits at the first and the last bit of the message', joined (message([1 end])));
  show ('mean of the bits 100 to 899', sprintf ('%.0f', sum (message(101:900)) / 800));
end

function ticks = exact_ticks (first, size_, depth)
  t = first:first + size_ - 1;
  ticks = t((floor (t / depth) + 2) * depth - 1 >= first + size_ - 1);
end

function examples (four)
  head ('Worked examples and exercises');
  names = {'5/7 with 4 bits', '171/133 with 5 bits'};
  bounds = [7 * 5, 15 * 10];
  for i = 1:2
    show ([names{i} ', bound and least width'], joined ([bounds(i), numel(dec2bin (bounds(i))) + 1]));
  end
  exact = exact_ticks (30, 100, 64);
  show ('100 pairs from tick 30, exact ticks', sprintf ('%d to %d, %d of 100', exact(1), exact(end), numel (exact)));
  show ('100 pairs from tick 30, shortest and longest walk of the others', joined ([127-63, 127-30]));
  whole = zeros (1, 2);
  sizes = [65 66];
  for i = 1:2
    whole(i) = sum (arrayfun (@(f) numel (exact_ticks (f, sizes(i), 64)) == sizes(i), 0:63));
  end
  show ('blocks of 65 and 66 pairs that are exact at every start', joined (whole));
  valid = [ones(1, 40), zeros(1, 20), ones(1, 30), zeros(1, 300)];
  last = [zeros(1, 89), 1, zeros(1, 300)];
  ticks = find (control (valid, last, 6, 64)(:, 8)).' - 1;
  show ('70 pairs with 20 idle clocks inside, edge of the first and the last bit', joined (ticks([258, 69 + 258])));
  row = rates ()(3, :);
  n = row(2);
  show ('3 dB, mean and mean square of the wrong bits in a message', sprintf ('%.3f %.3f', row(12) / n, row(14) / n));
  [~, half] = rate (row, 3);
  plain = 1.96 * sqrt (row(12)) / n / 1000;
  show ('3 dB, half interval by messages, by single bits, and their ratio', ...
        sprintf ('%.2fe-6 %.2fe-6 %.1f', half * 1e6, plain * 1e6, half / plain));
  [~, ~, widest] = forward (four, 2, 3 * ones (3, 2));
  show ('three pairs of highest values, difference in the last tick', joined (widest));
  show ('groups of 32 ticks, memory bits and latency', joined ([3*32*64 + 2*4*32, 4*32 + 3]));
end

function main ()
  global STATED USED WRONG
  read_stated ();
  four = labels (2, [5 7]);
  sixtyfour = labels (6, [121 91]);
  hand (four);
  specification (four, sixtyfour);
  difference (four);
  ends (four);
  clocks ();
  bench ();
  gates ();
  simulation ();
  depth ();
  examples (four);
  missing = setdiff (keys (STATED), USED);
  if (! isempty (missing))
    printf ('stated but never computed:\n');
    printf ('%s\n', missing{:});
  end
  if (! isempty (missing) || WRONG > 0)
    exit (1);
  end
  printf ('All chapter 89 numbers reproduced.\n');
end

main ();
