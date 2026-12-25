% Reproduce the numbers in chapter 97 of Error Correction Coding, "Turbo Decoder Architecture".
%
%   octave --no-window-system --norc --quiet octave/ch97_turbo_decoder_architecture.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge packages. It is the Octave twin of
% python/ch97_turbo_decoder_architecture.py and prints the same lines, which tools/compare-routes.sh
% checks. The simulated error counts are read from the records in data/ch97/.
%
% Places of the message are counted from 0. State s of the text is column s + 1 here, and every row of a
% metric matrix is one independent trellis. The four-state encoder has feedback 1 + D + D^2 and parity
% 1 + D^2. The branch metric of a tick is the sum of those of its two values whose bit is 0.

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

function out = listed (values, form)
  out = strtrim (sprintf ([form ' '], values));
end

function rows = records (name)
  folder = fullfile (fileparts (fileparts (mfilename ('fullpath'))), 'data', 'ch97');
  rows = dlmread (fullfile (folder, [name '.txt']), ' ', 1, 0);
end

% The trellis: next state and parity for state s and input u, and the two branches into each state.
function [to, par, from, bit] = trellis ()
  to = zeros (4, 2);
  par = zeros (4, 2);
  from = zeros (4, 2);
  bit = zeros (4, 2);
  seen = zeros (4, 1);
  for s = 0:3
    for u = 0:1
      newer = floor (s / 2);
      older = mod (s, 2);
      w = mod (u + newer + older, 2);
      e = 2 * w + newer;
      to(s + 1, u + 1) = e;
      par(s + 1, u + 1) = mod (w + older, 2);
      seen(e + 1) = seen(e + 1) + 1;
      from(e + 1, seen(e + 1)) = s;
      bit(e + 1, seen(e + 1)) = u;
    end
  end
end

% Arithmetic of one tick. The width 0 stands for unlimited integers.
function v = keep (v, width)
  if (width > 0)
    half = 2 ^ (width - 1);
    v = mod (v + half, 2 * half) - half;
  end
end

function m = join (a, b, width, table)
  gap = keep (a - b, width);
  m = b;
  m(gap >= 0) = a(gap >= 0);
  if (table)
    extra = [3, 2, 2, 2, 1, 1, 1, 1, 1, 0];
    m = keep (m + reshape (extra(min (abs (gap), 9) + 1), size (m)), width);
  end
end

function g = branch (s, u, v, q)
  persistent par
  if (isempty (par))
    [~, par] = trellis ();
  end
  g = (1 - u) * v + (1 - par(s + 1, u + 1)) * q;
end

function out = forward (a, v, q, width, table)
  persistent from bit
  if (isempty (from))
    [~, ~, from, bit] = trellis ();
  end
  out = a;
  for e = 1:4
    x = keep (a(:, from(e, 1) + 1) + branch (from(e, 1), bit(e, 1), v, q), width);
    y = keep (a(:, from(e, 2) + 1) + branch (from(e, 2), bit(e, 2), v, q), width);
    out(:, e) = join (x, y, width, table);
  end
end

function out = backward (b, v, q, width, table)
  persistent to
  if (isempty (to))
    to = trellis ();
  end
  out = b;
  for s = 0:3
    x = keep (b(:, to(s + 1, 1) + 1) + branch (s, 0, v, q), width);
    y = keep (b(:, to(s + 1, 2) + 1) + branch (s, 1, v, q), width);
    out(:, s + 1) = join (x, y, width, table);
  end
end

function e = extrinsic (a, b, q, width, table)
  persistent to par
  if (isempty (to))
    [to, par] = trellis ();
  end
  side = zeros (rows (a), 2);
  for u = 1:2
    r = a;
    for s = 1:4
      r(:, s) = keep (keep (a(:, s) + (1 - par(s, u)) * q, width) + b(:, to(s, u) + 1), width);
    end
    side(:, u) = join (join (r(:, 1), r(:, 2), width, table), join (r(:, 3), r(:, 4), width, table), width, table);
  end
  e = keep (side(:, 1) - side(:, 2), width);
end

% Both recursions over all columns of v and q, with the output of every place.
function [out, a, b] = decode (v, q, start, last, width, table)
  n = columns (v);
  a = cell (1, n + 1);
  a{1} = start;
  for t = 1:n
    a{t + 1} = forward (a{t}, v(:, t), q(:, t), width, table);
  end
  b = last;
  out = zeros (size (v));
  for t = n:-1:1
    out(:, t) = extrinsic (a{t}, b, q(:, t), width, table);
    b = backward (b, v(:, t), q(:, t), width, table);
  end
end

function out = encode (bits)
  [to, par] = trellis ();
  s = 0;
  out = zeros (size (bits));
  for t = 1:numel (bits)
    out(t) = par(s + 1, bits(t) + 1);
    s = to(s + 1, bits(t) + 1);
  end
  if (s ~= 0)
    printf ('the encoder does not end in state 00\n');
    exit (1);
  end
end

function x = interleave (t)
  x = mod (31 * t + 64 * t .* t, 1024);
end

function stop_if (wrong, reason)
  if (wrong)
    printf ('%s\n', reason);
    exit (1);
  end
end

% One half iteration of several units in step, cycle by cycle, as in the Python script.
function r = schedule (k, units, window, pipeline, trained, mixed)
  block = k / units;
  windows = block / window;
  late = trained;
  held = -ones (1, window);
  buffer = false (1, block);
  read_at = -ones (1, k);
  write_at = -ones (1, k);
  made = zeros (1, windows);
  peak = 0;
  active = 0;
  loads = 0;
  clashes = 0;
  base = (0:units - 1) * block;
  for cycle = 0:(windows + 1 + late) * window - 1
    slot = floor (cycle / window);
    i = mod (cycle, window);
    busy = 0;
    if (trained)
      load = slot * window + window - 1 - i;
    else
      load = slot * window + i;
    end
    if (slot < windows)
      loads = loads + 1;
      places = base + load;
      if (mixed)
        places = interleave (places);
      end
      clashes = clashes + units - numel (unique (floor (places / block)));
      read_at(places + 1) = cycle;
      buffer(load + 1) = true;
    end
    ahead = slot - late;
    behind = ahead - 1;
    if (trained && slot < windows && (slot >= 1 || units > 1))
      busy = busy + 1;
    end
    if (behind >= 0 && behind < windows)
      t = behind * window + window - 1 - i;
      address = mod (t, window);
      if (mod (behind, 2) == 1)
        address = window - 1 - address;
      end
      stop_if (held(address + 1) ~= t || ~buffer(t + 1), 'a unit reads a word that is not there');
      buffer(t + 1) = false;
      busy = busy + 1;
      made(behind + 1) = cycle;
      places = base + t;
      if (mixed)
        places = interleave (places);
      end
      clashes = clashes + units - numel (unique (floor (places / block)));
      write_at(places + 1) = cycle + pipeline;
    end
    if (ahead >= 0 && ahead < windows)
      t = ahead * window + i;
      stop_if (~buffer(t + 1), 'the forward recursion has no input');
      address = mod (t, window);
      if (mod (ahead, 2) == 1)
        address = window - 1 - address;
      end
      held(address + 1) = t;
      busy = busy + 1;
    end
    active = max (active, busy);
    peak = max (peak, sum (buffer));
  end
  stop_if (any (read_at < 0) || any (write_at < 0), 'a place is missing');
  stop_if (any (write_at <= read_at), 'a value is overwritten before it is read');
  % Values of the next unit's first window that are gone if they are asked for in a slot after the last.
  r.gone = 0;
  for i = 0:window - 1
    places = base(2:end) + window - 1 - i;
    if (mixed)
      places = interleave (places);
    end
    r.gone = r.gone + sum (write_at(places + 1) < block + i);
  end
  r.cycles = max (write_at) + 1;
  r.first = min (write_at) + 1;
  r.clashes = clashes;
  r.fresh = windows > 1 && made(1) < made(windows) - window + 1;
  r.line = listed ([r.cycles, r.first, window, peak, active, loads, clashes], '%d');
end

function [sets, widest] = reach (top_v, top_q)
  far = top_v + top_q + 3;
  todo = [0, 0, 0, 0; 0, -far, -far, -far];
  seen = zeros (0, 4);
  while (~isempty (todo))
    found = zeros (0, 4);
    for v = -top_v:top_v
      for q = -top_q:top_q
        n = forward (todo, v, q, 0, true);
        found = [found; n - n(:, 1)];
      end
    end
    found = unique (found, 'rows');
    if (~isempty (seen))
      found = setdiff (found, seen, 'rows');
    end
    seen = [seen; found];
    todo = found;
  end
  sets = rows (seen);
  widest = max (max (seen, [], 2) - min (seen, [], 2));
end

function widest = corners (ticks)
  level = [0, 0, 0, 0; 0, -160, -160, -160];
  widest = 0;
  for t = 1:ticks
    found = zeros (0, 4);
    for v = [-127, 127]
      for q = [-31, 31]
        found = [found; forward(level, v, q, 0, true)];
      end
    end
    level = found;
    widest = max (widest, max (max (level, [], 2) - min (level, [], 2)));
  end
end

function [v, q] = rough_values (count, places)
  x = 97;
  v = zeros (count, places);
  q = zeros (count, places);
  top = [127, 31];
  for r = 1:count
    for t = 1:places
      pair = [0, 0];
      for i = 1:2
        x = mod (16807 * x, 2147483647);
        n = mod (x, 4 * top(i) + 2);
        if (n <= 2 * top(i))
          pair(i) = n - top(i);
        elseif (mod (n, 2) == 1)
          pair(i) = top(i);
        else
          pair(i) = -top(i);
        end
      end
      v(r, t) = pair(1);
      q(r, t) = pair(2);
    end
  end
end

function bad = wrong_places (width, v, q)
  none = zeros (rows (v), 4);
  [out, a] = decode (v, q, none, none, 0, true);
  [other, c] = decode (v, q, none, none, width, true);
  bad = [sum(out(:) ~= other(:)), 0];
  for t = 1:numel (a)
    left = keep (c{t} - c{t}(:, 1), width);
    bad(2) = bad(2) + sum (any (left ~= a{t} - a{t}(:, 1), 2));
  end
end

function out = two_ticks (a, v, q)
  [~, ~, from, bit] = trellis ();
  out = a;
  for e = 1:4
    half = zeros (rows (a), 2);
    for j = 1:2
      m = from(e, j);
      second = branch (m, bit(e, j), v(:, 2), q(:, 2));
      sums = zeros (rows (a), 2);
      for i = 1:2
        s = from(m + 1, i);
        sums(:, i) = a(:, s + 1) + (branch (s, bit(m + 1, i), v(:, 1), q(:, 1)) + second);
      end
      half(:, j) = join (sums(:, 1), sums(:, 2), 0, true);
    end
    out(:, e) = join (half(:, 1), half(:, 2), 0, true);
  end
end

function v = exact (values)
  v = log (sum (exp (values)));
end

function c = cycles (units, window)
  c = 16 * (floor (1024 ./ units) + window + 4);
end

function out = rate (count)
  out = listed (1024 * 200 ./ count, '%.1f');
end

function out = wrong (table, decoders, db, iterations)
  out = zeros (1, 0);
  for d = decoders
    for i = iterations
      row = table(:, 1) == d & abs (table(:, 2) - db) < 1e-9 & table(:, 3) == i;
      out(end + 1) = table(row, 5);
    end
  end
end

function row = stop_row (table, rule, db)
  row = table(table(:, 1) == rule & abs (table(:, 2) - db) < 1e-9, 3:end);
end

function m = average (table, rule, db)
  row = stop_row (table, rule, db);
  m = sum (row(3:10) .* (1:8)) / row(11);
end

head ('A trellis cut in two');
small_v = [-1, 1, -1, -1, -3, -2, -1, -1];
small_q = [-1, -1, 1, 1, -3, -3, 2, -2];
known = [0, -99, -99, -99];
[out, a] = decode (small_v, small_q, known, known, 0, false);
ends = {known, zeros(1, 4), zeros(1, 4)};
for t = 8:-1:5
  ends{1} = backward (ends{1}, small_v(t), small_q(t), 0, false);
end
for t = 6:-1:5
  ends{3} = backward (ends{3}, small_v(t), small_q(t), 0, false);
end
part = cell (1, 3);
for n = 2:3
  part{n} = decode (small_v(1:4), small_q(1:4), known, ends{n}, 0, false) + small_v(1:4);
end
show ('sent parity bits', listed (encode ([1, 0, 1, 0, 1, 1, 1, 1]), '%d'), '1 1 0 1 1 1 0 1');
show ('outputs with the whole trellis', listed (out + small_v, '%d'), '-2 1 -1 1 -5 -6 -5 -5');
show ('first window from equal metrics', listed (part{2}, '%d'), '-4 3 -3 -2');
show ('first window after two training steps', listed (part{3}, '%d'), '-2 1 -1 1');
show ('backward metrics at the cut, whole trellis', listed (ends{1} - max (ends{1}), '%d'), '-5 0 -7 -7');
show ('backward metrics at the cut, trained', listed (ends{3} - max (ends{3}), '%d'), '-2 0 -3 -3');
show ('forward metrics before place 3', listed (a{4}, '%d'), '-1 0 -1 2');

head ('Memory for the metrics');
show ('bits for 1024 places', sprintf ('%d', 1024 * 4 * 11), '45056');
show ('bits for a window of 32', sprintf ('%d', 32 * 4 * 11), '1408');
show ('metrics for 6144 places and eight states', sprintf ('%d', 6144 * 8), '49152');

head ('Schedule');
one = schedule (1024, 1, 32, 4, true, false);
show ('one unit, trained: cycles, first output, vectors, words, recursions, loads, clashes', one.line, ...
      '1092 69 32 64 3 1024 0');
one = schedule (1024, 1, 32, 4, false, false);
show ('one unit, kept values', one.line, '1060 37 32 32 2 1024 0');
one = schedule (16, 1, 4, 0, true, false);
show ('the drawn example, trained', one.line, '24 9 4 8 3 16 0');
one = schedule (16, 1, 4, 0, false, false);
show ('the drawn example, kept', one.line, '20 5 4 4 2 16 0');
one = schedule (1024, 8, 32, 4, true, false);
show ('eight units, trained', one.line, '196 69 32 64 3 128 0');
names = {'in order', 'interleaved'};
units_of = [2, 4, 8, 16, 32];
for i = 1:2
  gone = zeros (1, 5);
  for j = 1:5
    one = schedule (1024, units_of(j), 32, 4, true, i == 2);
    gone(j) = one.gone;
  end
  show (['neighbor values gone in a late slot, 2 4 8 16 32 units, ' names{i}], listed (gone, '%d'), '32 96 224 0 0');
end
stated = {'164', '68'};
fresh = {'true', 'false'};
words = {'false', 'true'};
units = [8, 32];
for i = 1:2
  one = schedule (1024, units(i), 32, 4, false, false);
  two = schedule (1024, units(i), 32, 4, false, true);
  show (sprintf ('cycles with %d units', units(i)), sprintf ('%d', one.cycles), stated{i});
  show (sprintf ('bank clashes with %d units, in order and interleaved', units(i)), ...
        listed ([one.clashes, two.clashes], '%d'), '0 0');
  show (sprintf ('next unit has its new metrics in time with %d units', units(i)), words{one.fresh + 1}, fresh{i});
end

head ('Two ticks in one clock');
show ('adders and joins of two single steps', listed ([2 * 8, 2 * 4], '%d'), '16 8');
[to, par, from, bit] = trellis ();
routes = zeros (0, 6);
for e = 1:4
  for j = 1:2
    m = from(e, j);
    for i = 1:2
      s = from(m + 1, i);
      routes(end + 1, :) = [e, s, bit(m + 1, i), m, bit(e, j), ...
        branch(s, bit(m + 1, i), 1, 10) + branch(m, bit(e, j), 100, 1000)];
    end
  end
end
into = accumarray (routes(:, 1), 1);
show ('adders and joins of one double step', listed ([sum(into), sum(into - 1)], '%d'), '16 12');
[v, q] = rough_values (50, 64);
m = zeros (50, 4);
same = 0;
for t = 1:2:63
  single = forward (forward (m, v(:, t), q(:, t), 0, true), v(:, t + 1), q(:, t + 1), 0, true);
  both = two_ticks (m, v(:, [t, t + 1]), q(:, [t, t + 1]));
  same = same + sum (all (single == both, 2));
  m = single - max (single, [], 2);
end
show ('double steps equal to two single steps', sprintf ('%d of %d', same, 50 * 32), '1600 of 1600');
show ('four equal metrics, exact', sprintf ('%.3f', exact ([0, 0, 0, 0])), '1.386');
show ('four equal metrics, one correction', sprintf ('%.3f', log (2)), '0.693');
pair = [exact([5, 4]), exact([4.5, 2])];
show ('5 4 4.5 2 in pairs', listed ([pair, exact(pair), exact([5, 4, 4.5, 2])], '%.3f'), '5.313 4.579 5.705 5.705');
show ('best two of the four', sprintf ('%.3f', exact ([5, 4.5])), '5.474');
show ('different two-tick branch metrics', sprintf ('%d', numel (unique (routes(:, 6)))), '16');

head ('Width of a metric');
show ('branch range and bound', listed ([127 + 31, 2 * (127 + 31 + 3)], '%d'), '158 322');
[sets, widest] = reach (7, 3);
show ('small case: metric sets and widest spread', listed ([sets, widest], '%d'), '2107 15');
show ('small case: bound', sprintf ('%d', 2 * (7 + 3 + 3)), '26');
show ('widest spread from values at the clipping levels', sprintf ('%d', corners (6)), '222');
show ('sums in the recursion and at the output', listed ([322 + 158, 322 + 31 + 322, 675 + 6], '%d'), '480 675 681');
show ('sums in a double step', sprintf ('%d', 322 + 2 * 158 + 3), '641');
[v, q] = rough_values (100, 64);
widths = [11, 10, 9];
stated = {'0 0', '0 0', '2771 1895'};
for i = 1:3
  show (sprintf ('changed outputs and metric sets of 6400 and 6500, %d bits', widths(i)), ...
        listed (wrong_places (widths(i), v, q), '%d'), stated{i});
end
ranges = records ('ranges');
show ('widest measured spreads', listed (max (ranges(:, 2:3)), '%d'), '219 392');

head ('Cycles and memory of the design');
units = [1, 2, 4, 8, 16, 32];
show ('cycles allowed', sprintf ('%d', floor (1024 * 200 / 75)), '2730');
show ('cycles for 1 2 4 8 16 32 units', listed (cycles (units, 32), '%d'), '16960 8768 4672 2624 1600 1088');
show ('Mbit/s at 200 MHz', rate (cycles (units, 32)), '12.1 23.4 43.8 78.0 128.0 188.2');
show ('efficiency', listed ((1024 ./ units) ./ (1024 ./ units + 36), '%.3f'), '0.966 0.934 0.877 0.780 0.640 0.471');
show ('time of a block in microseconds', sprintf ('%.2f', 2624 / 200), '13.12');
show ('speedup of 32 over 8 units', sprintf ('%.2f', cycles (8, 32) / cycles (32, 32)), '2.41');
double_step = 16 * ((128 + 32) / 2 + 4);
show ('double steps: cycles, Mbit/s', sprintf ('%d %s', double_step, rate (double_step)), '1344 152.4');
show ('ratio of cycles', sprintf ('%.2f', 2624 / double_step), '1.95');
memory = [3080 * 6, 1024 * 8, 8 * 32 * 44, 8 * 32 * 14, 2 * (31 + 7) * 44, 1024];
show ('memory bits', listed (memory, '%d'), '18480 8192 11264 3584 3344 1024');
show ('sum, and with a second channel memory', listed ([sum(memory), sum(memory) + memory(1)], '%d'), '45888 64368');

head ('Error counts');
errors = records ('errors');
stops = records ('stops');
ebn0 = [0.4, 0.6, 0.8, 1.0, 1.2, 1.4];
total = zeros (1, 6);
for i = 1:6
  total(i) = errors(errors(:, 1) == 0 & abs (errors(:, 2) - ebn0(i)) < 1e-9 & errors(:, 3) == 8, 7);
end
show ('blocks for each Eb/N0', listed (total, '%d'), '14000 14000 28000 84000 84000 84000');
show ('noise variance at 1 dB', sprintf ('%.4f', 3080 / 1024 / 2 / 10 ^ 0.1), '1.1946');
show ('cost of the check bits in dB', sprintf ('%.3f', 10 * log10 (1024 / 1000)), '0.103');
table = {'floating point and integers, whole recursions', [0, 1], '832 887', '70 80';
         'equal start, windows 8 16 32 64', 2:5, '84000 77426 44347 11369', '83962 60084 24896 3719';
         'trained', 6:9, '10601 1045 896 888', '3115 81 81 80';
         'kept', 10:13, '4483 1923 1280 1057', '258 126 102 82';
         'kept, 8 units and 32 units', [14, 15], '1301 2133', '95 153'};
for i = 1:rows (table)
  show (['1.0 dB, ' table{i, 1}], listed (wrong (errors, table{i, 2}, 1.0, 8), '%d'), table{i, 3});
  show (['1.4 dB, ' table{i, 1}], listed (wrong (errors, table{i, 2}, 1.4, 8), '%d'), table{i, 4});
end
table = {1, 'whole', '84000 79519 37726 11777 4271 2035 1268 887';
         8, 'trained 32', '84000 79531 37720 11784 4283 2040 1284 896';
         12, 'kept 32', '84000 83220 57440 23045 8509 3795 2030 1280';
         10, 'kept 8', '84000 84000 81992 62692 34564 16819 8227 4483';
         14, '8 units', '84000 83293 58435 23779 8668 3799 2081 1301'};
for i = 1:rows (table)
  show (['1.0 dB by iteration, ' table{i, 2}], listed (wrong (errors, table{i, 1}, 1.0, 1:8), '%d'), table{i, 3});
end
show ('error rates at 1.0 dB, whole, 8 units, 32 units', ...
      listed (wrong (errors, [1, 14, 15], 1.0, 8) / 840, '%.2f%%'), '1.06% 1.55% 2.54%');
show ('trellis steps per place, 5 trained and 8 kept iterations', listed ([2 * 3 * 5, 2 * 2 * 8], '%d'), '30 32');

head ('Early stopping');
table = {0, 'agreement', '7.14 6.26 5.37 4.63 4.08 3.66', '6133 2781 2008 2270 1214 849', ...
         '6485 2931 1949 1472 359 75', '0 1 7917 37448 24525 8583 2927 2599';
         1, 'check bits', '6.89 5.88 4.90 4.14 3.58 3.18', '5996 2602 1648 1253 338 88', ...
         '5996 2602 1648 1253 338 88', '0 707 24863 34730 15133 4842 1704 2021'};
for i = 1:2
  mean_of = zeros (1, 6);
  left = zeros (1, 6);
  never = zeros (1, 6);
  for j = 1:6
    row = stop_row (stops, table{i, 1}, ebn0(j));
    mean_of(j) = average (stops, table{i, 1}, ebn0(j));
    never(j) = row(1);
    left(j) = row(2);
  end
  show (['average iterations, ' table{i, 2}], listed (mean_of, '%.2f'), table{i, 3});
  show (['wrong blocks, ' table{i, 2}], listed (left, '%d'), table{i, 4});
  show (['blocks that never meet the rule, ' table{i, 2}], listed (never, '%d'), table{i, 5});
  row = stop_row (stops, table{i, 1}, 1.0);
  show (['iterations made at 1.0 dB, ' table{i, 2}], listed (row(3:10), '%d'), table{i, 6});
end
last = zeros (1, 6);
for j = 1:6
  last(j) = wrong (errors, 14, ebn0(j), 8);
end
show ('wrong blocks after eight iterations', listed (last, '%d'), '6012 2627 1682 1301 359 95');
added = zeros (1, 6);
for j = 1:6
  row = stop_row (stops, 0, ebn0(j));
  added(j) = 100 * (row(2) - last(j)) / row(11);
end
show ('wrong blocks that agreement adds, in percent of all blocks', listed (added, '%.2f'), ...
      '0.86 1.10 1.16 1.15 1.02 0.90');
show ('average cycles at 1.0 dB', listed ([average(stops, 0, 1.0), average(stops, 1, 1.0)] * 328, '%.0f'), '1519 1358');
row = stop_row (stops, 1, 1.0);
late = sum (row(8:10));
show ('blocks with more than five iterations, check bits', sprintf ('%d %.1f%%', late, late / 840), '8567 10.2%');
show ('agreeing wrong blocks at least, 1.0 and 1.4 dB', listed ([2270 - 1472, 849 - 75], '%d'), '798 774');

head ('Examples and exercises');
places = interleave (128 * (0:7) + 5);
show ('places read by eight units at step 5', listed (places, '%d'), '731 603 475 347 219 91 987 859');
show ('their banks', listed (floor (places / 128), '%d'), '5 4 3 2 1 0 7 6');
show ('their addresses in the banks', listed (unique (mod (places, 128)), '%d'), '91');
show ('four units with windows of 64: memory bits, cycles', listed ([4 * 64 * 44, cycles(4, 64)], '%d'), '11264 5184');
show ('windows of 16 with 8 units: cycles, Mbit/s', sprintf ('%d %s', cycles (8, 16), rate (cycles (8, 16))), '2368 86.5');
kept = 2 * (63 + 7) * 44;
show ('windows of 16 with 8 units: kept values, bits saved in all', ...
      listed ([kept, 8 * 16 * (44 + 14) + 3344 - kept], '%d'), '6160 4608');
top = 2 * (63 + 15 + 3);
show ('narrower values: bound, recursion, output', listed ([top, top + 78, top + 15 + top + 6], '%d'), '162 240 345');
show ('three differences: bits saved', listed ([8 * 32 * 14, 2 * 38 * 14, 8 * 32 * 14 + 2 * 38 * 14], '%d'), ...
      '3584 1064 4648');
show ('120 Mbit/s: cycles allowed, with 16 units, memory bits, clock with double steps', sprintf ('%d %d %d %.1f', floor (1024 * 200 / 120), cycles (16, 32), 16 * 32 * 44, 120 * 1344 / 1024), '1706 1600 22528 157.5');
long = 11 * ((6144 / 8 + 32) / 2 + 4);
show ('LTE block: cycles, clock in MHz', sprintf ('%d %.1f', long, 326.4 * long / 6144), '4444 236.1');
show ('eight states: adders and joins, single and double', listed ([2 * 16, 2 * 8, 8 * 4, 8 * 3], '%d'), '32 16 32 24');
printf ('All chapter 97 numbers reproduced.\n');
