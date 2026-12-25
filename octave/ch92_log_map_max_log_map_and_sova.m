% Reproduce the numbers in chapter 92 of Error Correction Coding, "Log-MAP, Max-Log-MAP and SOVA".
%
%   octave --no-window-system --norc --quiet octave/ch92_log_map_max_log_map_and_sova.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge packages. It is the Octave twin of
% python/ch92_log_map_max_log_map_and_sova.py and prints the same lines, which tools/compare-routes.sh
% checks. The simulated error rates are read from the records in data/ch92/.
%
% A trellis is a cell array with one matrix for each tick, whose rows are the branches as state before,
% state after, input bit and two outputs. The branch metrics are a cell array with one matrix for each
% tick, with one row for each received word and one column for each branch. A larger metric is better.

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

function s = listed (form, values)
  s = strjoin (arrayfun (@(v) sprintf (form, v), values(:).', 'UniformOutput', false), ' ');
end

function s = whole (values)
  % whole numbers, with inf for an unlimited reliability
  s = lower (listed ('%d', values));
end

function s = truth (value)
  names = {'False', 'True'};
  s = names{value + 1};
end

function s = grouped (value)
  s = regexprep (sprintf ('%d', value), '(\d)(?=(\d{3})+$)', '$1,');
end

function s = grouped_list (values)
  s = strjoin (arrayfun (@grouped, values(:).', 'UniformOutput', false), ' ');
end

function s = digits (bits)
  s = char (bits(:).' + '0');
end

function s = states (numbers)
  live = find (isfinite (numbers));
  s = strjoin (arrayfun (@(i) sprintf ('%s:%d', dec2bin (i - 1, 2), numbers(i)), live, ...
                         'UniformOutput', false), ' ');
end

function M = patterns (k)
  % all rows of k bits, in the order of the numbers they spell
  M = mod (floor ((0:2^k-1)' ./ 2 .^ (k-1:-1:0)), 2);
end

function T = recursive (k)
  % the recursive systematic encoder with k message bits and two tail bits
  T = cell (1, k + 2);
  alive = 0;
  for t = 1:k+2
    B = zeros (0, 5);
    for s = alive
      newer = floor (s / 2);
      older = mod (s, 2);
      inputs = 0:1;
      if (t > k)
        inputs = older;
      end
      for u = inputs
        w = mod (u + older, 2);
        B(end+1, :) = [s, 2 * w + newer, u, u, mod(w + newer + older, 2)];
      end
    end
    T{t} = B;
    alive = unique (B(:, 2))';
  end
end

function T = shift_register (k)
  % the encoder without feedback with generators 5 and 7, newest bit first
  T = cell (1, k + 2);
  alive = 0;
  for t = 1:k+2
    B = zeros (0, 5);
    inputs = 0:1;
    if (t > k)
      inputs = 0;
    end
    for s = alive
      newer = floor (s / 2);
      older = mod (s, 2);
      for u = inputs
        B(end+1, :) = [s, 2 * u + newer, u, mod(u + older, 2), mod(u + newer + older, 2)];
      end
    end
    T{t} = B;
    alive = unique (B(:, 2))';
  end
end

function [bits, out] = words (T)
  % every path from state 0, in the order of its input bits
  state = 0;
  bits = zeros (1, 0);
  out = zeros (1, 0);
  for t = 1:numel (T)
    B = T{t};
    next = zeros (0, 1);
    nb = zeros (0, t);
    no = zeros (0, 2 * t);
    for i = 1:numel (state)
      for r = find (B(:, 1) == state(i))'
        next(end+1, 1) = B(r, 2);
        nb(end+1, :) = [bits(i, :), B(r, 3)];
        no(end+1, :) = [out(i, :), B(r, 4:5)];
      end
    end
    state = next;
    bits = nb;
    out = no;
  end
end

function c = correction (d)
  c = log1p (exp (-d));
end

function v = star (a, b)
  % ln(exp(a) + exp(b)), where -Inf stands for a missing number
  d = abs (a - b);
  d(isnan (d)) = Inf;
  v = max (a, b) + correction (d);
end

function e = entries (count, step, parts)
  e = floor (correction (((0:count-1) + 0.5) * step) * parts + 0.5) / parts;
end

function v = looked_up (d, table, step)
  i = floor (d / step) + 1;
  padded = [table, 0];
  v = padded(min (i, numel (padded)));
end

function v = constant (d)
  v = 0.5 * (d <= 1.5);
end

function W = hard (T, received, unit)
  % one unit for each output bit that agrees with the received word of a row
  W = cell (size (T));
  for t = 1:numel (T)
    B = T{t};
    W{t} = unit * ((received(:, 2*t-1) == B(:, 4)') + (received(:, 2*t) == B(:, 5)'));
  end
end

function W = soft (T, values)
  % received values, with bit 0 sent as +1 and bit 1 as -1
  W = cell (size (T));
  for t = 1:numel (T)
    B = T{t};
    W{t} = values(2*t-1) * (1 - 2 * B(:, 4)') + values(2*t) * (1 - 2 * B(:, 5)');
  end
end

function W = primed (T, W, prior)
  % the metric with the logarithm of the prior added to the branches of input 0
  for t = 1:numel (prior)
    W{t} = W{t} + prior(t) * (T{t}(:, 3)' == 0);
  end
end

function [F, K, L] = passes (T, k, W, join)
  % forward metrics, backward metrics and the output of each message bit, one row for each word
  n = numel (T);
  tall = rows (W{1});
  F = K = cell (1, n + 1);
  F{1} = K{n+1} = [zeros(tall, 1), -Inf(tall, 3)];
  for t = 1:n
    new = -Inf (tall, 4);
    for r = 1:rows (T{t})
      a = T{t}(r, 1) + 1;
      b = T{t}(r, 2) + 1;
      new(:, b) = join (new(:, b), F{t}(:, a) + W{t}(:, r));
    end
    F{t+1} = new;
  end
  L = zeros (tall, k);
  for t = n:-1:1
    new = -Inf (tall, 4);
    side = -Inf (tall, 2);
    for r = 1:rows (T{t})
      a = T{t}(r, 1) + 1;
      b = T{t}(r, 2) + 1;
      u = T{t}(r, 3) + 1;
      value = K{t+1}(:, b) + W{t}(:, r);
      new(:, a) = join (new(:, a), value);
      side(:, u) = join (side(:, u), F{t}(:, a) + value);
    end
    K{t} = new;
    if (t <= k)
      L(:, t) = side(:, 1) - side(:, 2);
    end
  end
end

function [metric, out, log] = sova (T, k, W, second, keeps)
  % the Viterbi algorithm with a reliability for every message bit of every survivor
  %
  % At a merge the reliabilities are lowered where the two paths' bits differ, and with second set
  % also where they agree. A tie keeps the branch that is listed first.
  log = {};
  M = [0, -Inf(1, 3)];
  bits = zeros (4, 0);
  trust = zeros (4, 0);
  for t = 1:numel (T)
    B = T{t};
    nm = -Inf (1, 4);
    nb = nt = zeros (4, t);
    met = false (1, 4);
    for r = 1:rows (B)
      a = B(r, 1) + 1;
      b = B(r, 2) + 1;
      m = M(a) + W{t}(r);
      pb = [bits(a, :), B(r, 3)];
      pt = [trust(a, :), Inf];
      if (! met(b))
        met(b) = true;
        nm(b) = m;
        nb(b, :) = pb;
        nt(b, :) = pt;
        continue;
      end
      if (m > nm(b))
        gap = m - nm(b);
        kb = pb; kt = pt; db = nb(b, :); dt = nt(b, :);
        nm(b) = m;
      else
        gap = nm(b) - m;
        kb = nb(b, :); kt = nt(b, :); db = pb; dt = pt;
      end
      differ = kb != db;
      low = kt;
      low(differ) = min (kt(differ), gap);
      if (second)
        low(! differ) = min (kt(! differ), gap + dt(! differ));
      end
      nb(b, :) = kb;
      nt(b, :) = low;
      if (keeps)
        log{end+1} = struct ('tick', t, 'state', b - 1, 'keep', kb, 'drop', db, 'gap', gap, ...
                             'low', low, 'first', [kt(1), dt(1)]);
      end
    end
    M = nm;
    bits = nb;
    trust = nt;
  end
  metric = M(1);
  out = (1 - 2 * bits(1, 1:k)) .* trust(1, 1:k);
end

function W = row_of (all, i)
  W = cellfun (@(w) w(i, :), all, 'UniformOutput', false);
end

function [zero, one] = best_paths (T, k, received)
  % the best number of agreements with each value of each message bit, over a list of all paths
  [bits, out] = words (T);
  zero = one = zeros (rows (received), k);
  agree = received * out' + (1 - received) * (1 - out');
  for i = 1:k
    zero(:, i) = max (agree(:, bits(:, i) == 0), [], 2);
    one(:, i) = max (agree(:, bits(:, i) == 1), [], 2);
  end
end

function s = agreements (word)
  [~, out] = words (recursive (3));
  s = listed ('%d', sum (out == word, 2));
end

function R = records (name)
  % the numbers of a record, and the word in the column that is not a number
  file = fullfile (fileparts (mfilename ('fullpath')), '..', 'data', 'ch92', [name '.txt']);
  lines = strsplit (strtrim (fileread (file)), "\n");
  R = struct ('name', {}, 'row', {});
  for i = 1:numel (lines)
    if (lines{i}(1) != '#')
      parts = strsplit (strtrim (lines{i}), ' ');
      numbers = str2double (parts);
      word = parts(isnan (numbers));
      if (isempty (word))
        word = {''};
      end
      R(end+1) = struct ('name', word{1}, 'row', numbers(! isnan (numbers)));
    end
  end
end

function v = received_word ()
  v = [0 1 0 1 0 1 0 0 0 0];
end

function opening ()
  head ('Weights and their logarithms');
  four = [7 4 6 3];
  unit = log (9);
  show ('weights of the four words', grouped_list (9 .^ four), '4,782,969 6,561 531,441 729');
  show ('their sum', grouped (sum (9 .^ four)), '5,321,700');
  show ('their logarithms', listed ('%.3f', four * unit), '15.381 8.789 13.183 6.592');
  show ('logarithm of the two largest together', sprintf ('%.3f', star (7 * unit, 6 * unit)), '15.486');
  show ('the correction in it', sprintf ('%.3f', correction (unit)), '0.105');
  total = 7 * unit;
  for d = four(2:4)
    total = star (total, d * unit);
  end
  show ('logarithm of the sum of all four', sprintf ('%.3f %.3f', total, log (5321700)), '15.487 15.487');
  show ('largest logarithm alone', sprintf ('%.3f', 7 * unit), '15.381');
  show ('added by the other three together', sprintf ('%.3f', total - 7 * unit), '0.107');
  T = shift_register (1000);
  n = numel (T);
  received = double (mod (0:2*n-1, 10) == 9);
  chance = log ([0.01, 0.09, 0.81]);
  now = [0, -Inf(1, 3)];
  for t = 1:n
    B = T{t};
    new = -Inf (1, 4);
    for r = 1:rows (B)
      agree = (B(r, 4) == received(2*t-1)) + (B(r, 5) == received(2*t));
      value = now(B(r, 1) + 1) + chance(agree + 1) + (t <= 1000) * log (0.5);
      new(B(r, 2) + 1) = star (new(B(r, 2) + 1), value);
    end
    now = new;
  end
  show ('natural and common logarithm at the end of the long block', ...
        sprintf ('%.1f %.1f', now(1), now(1) / log (10)), '-1340.8 -582.3');
end

function corrections ()
  head ('The correction');
  show ('correction at 0, 1, 2 and 4', listed ('%.3f', correction ([0 1 2 4])), '0.693 0.313 0.127 0.018');
  grid = (0:10000) / 1000;
  exact = correction (grid);
  show ('falls from each grid point to the next', truth (all (diff (exact) < 0)), 'True');
  show ('eight entries', listed ('%.4f', entries (8, 0.5, 16)), ...
        '0.5625 0.3750 0.2500 0.1875 0.1250 0.0625 0.0625 0.0000');
  kinds = [4 1 8; 8 0.5 16; 16 0.25 32];
  worst = place = zeros (1, 3);
  for i = 1:3
    table = entries (kinds(i, 1), kinds(i, 2), kinds(i, 3));
    [worst(i), at] = max (abs (looked_up (grid, table, kinds(i, 2)) - exact));
    place(i) = grid(at);
  end
  show ('largest error with 4, 8 and 16 entries', listed ('%.4f', worst), '0.1931 0.1306 0.0681');
  show ('where it is found', listed ('%.1f', place), '0.0 0.0 0.0');
  [worst, at] = max (abs (constant (grid) - exact));
  show ('largest error of the constant, and where', sprintf ('%.4f %.1f', worst, grid(at)), '0.2986 1.5');
  show ('largest error of the maximum alone', sprintf ('%.4f', max (exact)), '0.6931');
  n = 1:99;
  show ('n equal numbers give ln n more, largest rounding error below 1e-12', ...
        truth (max (abs (star (log (n), 0) - log (n + 1))) < 1e-12), 'True');
end

function small_trellis ()
  head ('The small trellis in logarithms');
  T = recursive (3);
  unit = log (9);
  word = received_word ();
  [~, ~, out] = passes (T, 3, hard (T, word, unit), @star);
  show ('log-MAP outputs', listed ('%.3f', out), '-2.092 4.486 -2.080');
  [bits, code] = words (T);
  weight = 9 .^ sum (code == word, 2);
  listing = zeros (1, 3);
  for i = 1:3
    listing(i) = log (sum (weight(bits(:, i) == 0)) / sum (weight(bits(:, i) == 1)));
  end
  show ('largest difference from chapter 91 below 1e-12', truth (max (abs (out - listing)) < 1e-12), 'True');
  [F, K, out] = passes (T, 3, hard (T, word, 1), @max);
  stated = {'00:1 10:1', '00:2 01:3 10:2 11:1', '00:4 01:4 10:4 11:3', '00:6 01:5', '00:8'};
  for t = 1:5
    show (sprintf ('max forward, tick %d', t), states (F{t+1}), stated{t});
  end
  stated = {'00:8', '00:6 10:7', '00:5 01:5 10:4 11:3', '00:4 01:2 10:1 11:1', '00:2 01:0'};
  for t = 1:5
    show (sprintf ('max backward, tick %d', t - 1), states (K{t}), stated{t});
  end
  [zero, one] = best_paths (T, 3, word);
  show ('best agreements with bit 0 and bit 1', strjoin (arrayfun (@(a, b) sprintf ('%d/%d', a, b), ...
        zero, one, 'UniformOutput', false), ' '), '7/8 8/6 7/8');
  show ('max-log-MAP outputs in units of ln 9', whole (out), '-1 2 -1');
  show ('max-log-MAP outputs', listed ('%.3f', out * unit), '-2.197 4.394 -2.197');
  every = patterns (10);
  W = hard (T, every, 1);
  [~, ~, top] = passes (T, 3, W, @max);
  [~, ~, full] = passes (T, 3, hard (T, every, unit), @star);
  [zero, one] = best_paths (T, 3, every);
  agree = 0;
  for i = 1:rows (every)
    [~, path] = sova (T, 3, row_of (W, i), false, false);
    agree = agree + all (top(i, :) == 0 | (top(i, :) > 0) == (path > 0));
  end
  show ('words where the output is the difference of two best paths', ...
        sprintf ('%d', sum (all (top == zero - one, 2))), '1024');
  show ('words where every nonzero output has the sign of the path kept', sprintf ('%d', agree), '1024');
  show ('words with an output of 0', sprintf ('%d', sum (any (top == 0, 2))), '264');
  show ('largest gap between the outputs, and its bound', ...
        sprintf ('%.3f %.3f', max (abs (top * unit - full)(:)), log (4)), '0.798 1.386');
  show ('words with a decision that differs at p = 0.1', sprintf ('%d', sum (any (top .* full < 0, 2))), '0');
end

function channel_value ()
  head ('The channel''s scale');
  T = recursive (3);
  word = received_word ();
  told = [0 0 0 0 0 0 0 1 1 1];
  [~, ~, right] = passes (T, 3, hard (T, word, log (9)), @star);
  show ('log-MAP told p = 0.1', listed ('%.3f', right), '-2.092 4.486 -2.080');
  [~, ~, wrong] = passes (T, 3, hard (T, word, log (4)), @star);
  show ('log-MAP told p = 0.2', listed ('%.3f', wrong), '-1.168 2.922 -1.108');
  show ('first output if it scaled', sprintf ('%.3f', right(1) * log (4) / log (9)), '-1.320');
  [~, ~, top] = passes (T, 3, hard (T, word, 1), @max);
  show ('max-log-MAP told p = 0.2', listed ('%.3f', top * log (4)), '-1.386 2.773 -1.386');
  every = patterns (10);
  [~, ~, a] = passes (T, 3, hard (T, every, log (9)), @star);
  [~, ~, b] = passes (T, 3, hard (T, every, log (1.5)), @star);
  changed = any (a .* b < 0 & min (abs (a), abs (b)) > 1e-9, 2);
  show ('words with a decision that changes from p = 0.1 to p = 0.4', sprintf ('%d', sum (changed)), '128');
  [~, ~, a] = passes (T, 3, hard (T, told, log (9)), @star);
  show ('one of them, told 0.1', listed ('%.3f', a), '2.302 6.582 -1.504');
  [~, ~, b] = passes (T, 3, hard (T, told, log (1.5)), @star);
  show ('the same, told 0.4', listed ('%.3f', b), '0.690 1.079 0.131');
  [~, ~, c] = passes (T, 3, hard (T, told, 1), @max);
  show ('the same, max-log-MAP', whole (c), '1 3 -1');
  show ('agreements of the eight words', agreements (told), '7 8 4 5 7 2 4 3');
end

function [metric, first, second, log] = merges (word)
  T = recursive (3);
  W = hard (T, word, 1);
  [metric, first, log] = sova (T, 3, W, false, true);
  [~, second] = sova (T, 3, W, true, false);
  place = cellfun (@(m) 10 * m.tick + m.state, log);
  [~, order] = sort (place);
  log = log(order);
end

function show_merges (log, stated)
  for i = 1:numel (stated)
    m = log{i};
    show (sprintf ('tick %d, state %s', m.tick, dec2bin (m.state, 2)), ...
          sprintf ('%s over %s by %d: %s', digits (m.keep), digits (m.drop), m.gap, whole (m.low)), stated{i});
  end
end

function reliabilities ()
  head ('SOVA by hand');
  T = recursive (3);
  [metric, first, second, log] = merges (received_word ());
  show_merges (log, {'101 over 000 by 1: 1 inf 1', '010 over 111 by 3: 3 inf 3', '100 over 001 by 1: 1 inf 1', ...
                     '110 over 011 by 1: 1 inf 1', '1010 over 0101 by 2: 1 2 1 2', ...
                     '1000 over 1101 by 1: 1 1 1 1', '10100 over 10001 by 3: 1 2 1 2 3'});
  show ('number of merges', sprintf ('%d', numel (log)), '7');
  show ('metric and outputs, both rules', sprintf ('%d: %s, %s', metric, whole (first), whole (second)), ...
        '8: -1 2 -1, -1 2 -1');
  weak = [0 0 0 0 0 0 0 1 1 0];
  [metric, first, second, log] = merges (weak);
  show_merges (log, {'000 over 101 by 5: 5 inf 5', '010 over 111 by 1: 1 inf 1', '001 over 100 by 1: 1 inf 1', ...
                     '011 over 110 by 1: 1 inf 1', '0000 over 0101 by 3: 5 3 5 3', ...
                     '0010 over 0111 by 3: 1 3 1 3', '00000 over 00101 by 1: 5 3 1 3 1'});
  show ('outputs of the two rules', [whole(first), ', ', whole(second)], '5 3 1, 2 3 1');
  [~, ~, top] = passes (T, 3, hard (T, weak, 1), @max);
  show ('max-log-MAP outputs', whole (top), '2 3 1');
  show ('agreements of the eight words', agreements (weak), '8 7 5 4 6 3 3 4');

  head ('The two rules on every word');
  every = patterns (10);
  W = hard (T, every, 1);
  [~, ~, top] = passes (T, 3, W, @max);
  one = two = zeros (rows (every), 3);
  for i = 1:rows (every)
    [~, one(i, :)] = sova (T, 3, row_of (W, i), false, false);
    [~, two(i, :)] = sova (T, 3, row_of (W, i), true, false);
  end
  show ('words where the second rule gives the max-log-MAP reliabilities', ...
        sprintf ('%d', sum (all (abs (two) == abs (top), 2))), '1024');
  show ('words where the first rule is larger, and smaller, somewhere', ...
        sprintf ('%d %d', sum (any (abs (one) > abs (top), 2)), sum (any (abs (one) < abs (top), 2))), '388 0');
  equal = below = cases = 0;
  for build = 1:2
    for k = 1:8
      if (build == 1)
        T = recursive (k);
      else
        T = shift_register (k);
      end
      for shift = 0:11
        i = 0:2*k+3;
        values = (mod (37 * i .^ 2 + 11 * i + 5 * shift, 23) - 11) / 4;
        prior = (mod (7 * (0:k-1) + shift, 9) - 4) / 2;
        W = primed (T, soft (T, values), prior);
        [~, ~, top] = passes (T, k, W, @max);
        [~, one] = sova (T, k, W, false, false);
        [~, two] = sova (T, k, W, true, false);
        equal = equal + all (abs (two) == abs (top));
        below = below + any (abs (one) < abs (top));
        cases = cases + 1;
      end
    end
  end
  show ('soft blocks with priors: tested, equal, smaller somewhere', ...
        sprintf ('%d %d %d', cases, equal, below), '192 192 0');
end

function splitting ()
  head ('Parts of the output');
  T = recursive (3);
  unit = log (9);
  word = received_word ();
  [~, ~, full] = passes (T, 3, hard (T, word, unit), @star);
  [~, ~, top] = passes (T, 3, hard (T, word, 1), @max);
  parts = 1 - 2 * word([1 3 5]);
  show ('systematic parts in units of ln 9', whole (parts), '1 1 1');
  show ('extrinsic, max-log-MAP in units of ln 9', whole (top - parts), '-2 1 -2');
  show ('extrinsic, max-log-MAP', listed ('%.3f', (top - parts) * unit), '-4.394 2.197 -4.394');
  show ('extrinsic, log-MAP', listed ('%.3f', full - parts * unit), '-4.289 2.289 -4.277');
  kept = cases = 0;
  for t = 1:3
    for prior = [-3 0 2]
      for flip = 0:1
        changed = word;
        changed(2*t-1) = mod (changed(2*t-1) + flip, 2);
        ratios = zeros (1, 3);
        ratios(t) = prior;
        [~, ~, out] = passes (T, 3, primed (T, hard (T, changed, 1), ratios), @max);
        kept = kept + (out(t) - prior - (1 - 2 * changed(2*t-1)) == top(t) - parts(t));
        cases = cases + 1;
      end
    end
  end
  show ('changes of a bit''s own prior and value that leave its extrinsic part', ...
        sprintf ('%d of %d', kept, cases), '18 of 18');
end

function E = errors_of (R, name)
  % one row for each point: wrong bits, wrong messages, squares, paired squares, messages
  E = zeros (0, 5);
  for i = 1:numel (R)
    if (strcmp (R(i).name, name))
      E(end+1, :) = [R(i).row(3:6), R(i).row(2)];
    end
  end
end

function [r, h] = ratio_of (row, base)
  r = row(:, 1) ./ base(:, 1);
  cross = (row(:, 3) + base(:, 3) - row(:, 4)) / 2;
  h = 1.96 * sqrt (row(:, 3) - 2 * r .* cross + r .^ 2 .* base(:, 3)) ./ base(:, 1);
end

function simulated ()
  head ('Simulated error rates');
  R = records ('errors');
  base = errors_of (R, 'log');
  show ('messages', grouped (sum (base(:, 5))), '780,000');
  show ('wrong bits of log-MAP', grouped_list (base(:, 1)), '3,245,975 1,637,131 1,572,702 890,752 364,816');
  rates = base(:, 1) ./ base(:, 5) / 1000;
  show ('bit error rate of log-MAP', listed ('%.2e', rates), '8.11e-02 4.09e-02 1.57e-02 4.45e-03 9.12e-04');
  kinds = {'table', '1.001 1.001 1.001 1.000 1.000', '0.0004'; 'constant', '1.014 1.010 1.007 1.003 1.002', '0.0008'; ...
           'max', '1.065 1.046 1.027 1.014 1.007', '0.0011'; 'double', '1.032 1.023 1.013 1.007 1.004', '0.0010'; ...
           'half', '1.215 1.225 1.173 1.096 1.040', '0.0020'};
  for i = 1:rows (kinds)
    [r, h] = ratio_of (errors_of (R, kinds{i, 1}), base);
    show (['wrong bits over those of log-MAP, ', kinds{i, 1}], listed ('%.3f', r), kinds{i, 2});
    show (['widest half interval, ', kinds{i, 1}], sprintf ('%.4f', max (h)), kinds{i, 3});
  end
  top = errors_of (R, 'max');
  slope = log10 (rates(3) / rates(4));
  show ('decibels that the max-log ratio is worth at 2 dB', ...
        sprintf ('%.2f', log10 (top(3, 1) / base(3, 1)) / slope), '0.02');
  show ('SOVA counts equal those of max-log-MAP', ...
        truth (isequal (top, errors_of (R, 'sova1')) && isequal (top, errors_of (R, 'sova2'))), 'True');
  S = records ('sova');
  S = vertcat (S.row);
  show ('bits where SOVA decides otherwise than max-log-MAP', sprintf ('%d', sum (S(:, 3))), '0');
  show ('percent of bits with a larger reliability', listed ('%.1f', S(:, 4) ./ S(:, 2) / 10), ...
        '40.0 36.9 33.0 28.9 24.9');
  show ('percent by which the average reliability is larger', listed ('%.1f', 100 * S(:, 5) ./ S(:, 6)), ...
        '19.3 13.9 9.6 6.5 4.4');
end

function [middle, half] = best_factor (R, name, point)
  % the factor with the smallest average loss, from each of twenty parts
  values = [];
  for i = 1:numel (R)
    if (strcmp (R(i).name, name) && R(i).row(1) == point)
      sums = R(i).row(3:end);
      [~, at] = min (sums(2:end-1));
      a = sums(at);
      b = sums(at+1);
      c = sums(at+2);
      values(end+1) = 0.40 + 0.05 * (at + (a - c) / (2 * (a - 2 * b + c)));
    end
  end
  middle = mean (values);
  half = 2.093 * std (values) / sqrt (numel (values));
end

function confidence ()
  head ('Stated and observed error shares');
  R = records ('bins');
  N = vertcat (R.row);
  names = {R.name}';
  pick = @(p, name, i) N(N(:, 1) == p & N(:, 2) == i & strcmp (names, name), 3:5);
  kinds = {'log', '1,275,529 2,026 0.00164 0.00159', '0.0118 0.0118'; ...
           'max', '2,068,893 11,187 0.00162 0.00541', '0.0117 0.0312'; ...
           'sova1', '3,081,439 33,796 0.00160 0.01097', '0.0116 0.0392'};
  for i = 1:3
    b = pick (0, kinds{i, 1}, 6);
    show (['0 dB, magnitudes from 6 to 7, ', kinds{i, 1}], ...
          sprintf ('%s %s %.5f %.5f', grouped (b(1)), grouped (b(2)), b(3) / b(1), b(2) / b(1)), kinds{i, 2});
  end
  for i = 1:3
    b = pick (0, kinds{i, 1}, 4);
    show (['0 dB, magnitudes from 4 to 5, ', kinds{i, 1}, ', stated and observed'], ...
          sprintf ('%.4f %.4f', b(3) / b(1), b(2) / b(1)), kinds{i, 3});
  end
  b = pick (3, 'max', 6);
  show ('3 dB, magnitudes from 6 to 7, max, observed over stated', sprintf ('%.1f', b(2) / b(3)), '1.4');
  mine = N(strcmp (names, 'log') & N(:, 4) >= 1000, :);
  show ('log-MAP bins with 1,000 errors, and largest relative difference', ...
        sprintf ('%d %.3f', rows (mine), max (abs (mine(:, 4) ./ mine(:, 5) - 1))), '44 0.043');

  head ('The factor');
  R = records ('loss');
  middle = half = zeros (3, 5);
  stated = {'1.00 1.00 1.00 1.00 1.00', '0.74 0.83 0.90 0.94 0.97', '0.71 0.78 0.85 0.90 0.95'};
  for i = 1:3
    for p = 0:4
      [middle(i, p+1), half(i, p+1)] = best_factor (R, kinds{i, 1}, p);
    end
    show (['best factor, ', kinds{i, 1}], listed ('%.2f', middle(i, :)), stated{i});
  end
  show ('widest half interval', sprintf ('%.4f', max (half(:))), '0.0013');
  show ('largest distance of the log-MAP factor from 1', sprintf ('%.4f', max (abs (middle(1, :) - 1))), '0.0018');
  N = vertcat (R.row);
  names = {R.name}';
  total = @(name, at) sum (N(N(:, 1) == 0 & strcmp (names, name), 2 + at)) / 4e7;
  show ('average loss at 0 dB: log-MAP, max-log-MAP with 1 and with 0.75', ...
        listed ('%.4f', [total('log', 13), total('max', 13), total('max', 8)]), '0.3649 0.3894 0.3770');
  gains = zeros (1, 5);
  for p = 0:4
    whole = @(name) sum (N(N(:, 1) == p & strcmp (names, name), 3:17), 1);
    plain = whole ('max');
    exact = whole ('log');
    gains(p + 1) = 100 * (plain(13) - min (plain)) / (plain(13) - exact(13));
  end
  show ('percent of the difference recovered by the best factor of the grid', listed ('%.0f', gains), '51 38 28 18 2');
end

function c = count (number, kept, second)
  % operations of one message tick, counted one at a time as the text describes them
  adds = joins = 0;
  for s = 1:number
    adds = adds + 2;
    joins = joins + 1;
  end
  for s = 1:number
    adds = adds + 2;
    joins = joins + 1;
  end
  for u = 1:2
    adds = adds + number;
    joins = joins + number - 1;
  end
  adds = adds + 1;
  bits = extra = least = 0;
  for s = 1:number
    for i = 1:kept
      bits = bits + 1;
      extra = extra + second;
      least = least + 1;
    end
  end
  c = [adds, joins, 2 * number, number, bits, extra, least];
end

function work ()
  head ('Operations of one message tick');
  sizes = [4 8 64];
  stated = {'25 14 8 4', '49 30 16 8', '385 254 128 64'};
  two = {'25 14', '49 30', '385 254'};
  for i = 1:3
    c = count (sizes(i), 0, false);
    show (sprintf ('%d states: additions, joins, Viterbi additions, selections', sizes(i)), whole (c(1:4)), stated{i});
    show ('the formulas 6S + 1 and 4S - 2', whole ([6 * sizes(i) + 1, 4 * sizes(i) - 2]), two{i});
  end
  c = count (4, 20, true);
  show ('4 states, 20 kept ticks: bit comparisons, additions, minimums', whole (c(5:7)), '80 80 80');
end

function examples ()
  head ('Examples and exercises');
  unit = log (9);
  table = entries (8, 0.5, 16);
  values = sort ([7 4 6 3] * unit, 'descend');
  total = values(1);
  met = read = zeros (1, 3);
  for i = 1:3
    met(i) = total - values(i+1);
    read(i) = looked_up (met(i), table, 0.5);
    total = total + read(i);
  end
  show ('differences met', listed ('%.3f', met), '2.197 6.717 8.914');
  show ('entries read', listed ('%.3f', read), '0.125 0.000 0.000');
  show ('result and its error', sprintf ('%.3f %.3f', total, total - log (5321700)), '15.506 0.018');
  T = recursive (3);
  word = received_word ();
  [~, ~, out] = passes (T, 3, primed (T, hard (T, word, unit), [unit 0 0]), @star);
  show ('prior 0.9 for the first bit, log-MAP', sprintf ('%.3f', out(1)), '0.105');
  [~, ~, out] = passes (T, 3, primed (T, hard (T, word, 1), [1 0 0]), @max);
  show ('prior 0.9 for the first bit, max-log-MAP', sprintf ('%d', out(1)), '0');
  [~, ~, out] = passes (T, 3, primed (T, hard (T, word, 2), [1 0 0]), @max);
  show ('the same with the channel part doubled', sprintf ('%d', out(1)), '-1');
  show ('scaled value 0.74 times 5', sprintf ('%.2f', 0.74 * 5), '3.70');
  show ('its error probability before and after', ...
        sprintf ('%.4f %.4f', 1 / (1 + exp (5)), 1 / (1 + exp (3.7))), '0.0067 0.0241');
  show ('max-star of 2 and 2.5, with the exact correction and the constant', ...
        sprintf ('%.3f %.3f', star (2, 2.5), 2.5 + constant (0.5)), '2.974 3.000');
  show ('eight equal numbers', sprintf ('%.3f', log (8)), '2.079');
  other = [0 0 0 0 0 0 1 0 1 0];
  [~, first, second, log_] = merges (other);
  m = log_{end};
  show ('last merge of the other word', sprintf ('%s over %s by %d, first bit %d and %d', ...
        digits (m.keep), digits (m.drop), m.gap, m.first), '00000 over 01111 by 2, first bit 5 and 1');
  show ('its first bit by the two rules', whole ([first(1), second(1)]), '5 3');
  show ('agreements of its eight words', agreements (other), '8 5 5 6 4 3 5 4');
end

function main ()
  opening ();
  corrections ();
  small_trellis ();
  channel_value ();
  reliabilities ();
  splitting ();
  simulated ();
  confidence ();
  work ();
  examples ();
  printf ('All chapter 92 numbers reproduced.\n');
end

main ();
