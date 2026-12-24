% Reproduce the numbers in chapter 85 of Error Correction Coding, "Sequential and Threshold Decoding".
%
%   octave --no-window-system --norc --quiet octave/ch85_sequential_and_threshold_decoding.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge packages. It is the Octave twin of
% python/ch85_sequential_and_threshold_decoding.py and prints the same lines, which tools/compare-routes.sh
% checks.
%
% A code is a structure with its memory m and two tables over the states, out for the output pair of a branch
% as a number from 0 to 3 and after for the state it reaches. Row s + 1 belongs to state s and column b + 1
% to message bit b. A path of n branches is the number whose n binary digits are its message bits, first bit
% first. The stack algorithm and the threshold decoder work on all rows of received words at once.

1;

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
  name = fullfile (fileparts (mfilename ('fullpath')), '..', 'data', 'ch85', name);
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

function s = commas (n)
  s = sprintf ('%d', n);
  for i = numel (s)-3:-3:1
    s = [s(1:i) ',' s(i+1:end)];
  end
end

function s = path_name (path, ticks)
  s = 'root';
  if (ticks > 0)
    s = dec2bin (path, ticks);
  end
end

function n = ones_in (values)
  n = zeros (size (values));
  while (any (values(:)))
    n += mod (values, 2);
    values = floor (values / 2);
  end
end

% The number of bits in which the pairs of x and y differ, where a single row stands for every row.
function n = differences (x, y)
  n = ones_in (bitxor (x + zeros (size (y)), y + zeros (size (x))));
end

function c = code (g1, g2, m)
  c.m = m;
  window = (0:2^m-1)' + [0 2^m];
  c.out = 2 * mod (ones_in (bitand (window, g1)), 2) + mod (ones_in (bitand (window, g2)), 2); % g1 gives the first bit
  c.after = floor (window / 2);
end

% The output pairs of the ended words of all messages of k bits, one row for each message.
function words = ended_words (c, k)
  words = zeros (2^k, k + c.m);
  state = zeros (2^k, 1);
  for t = 1:k+c.m
    bit = zeros (2^k, 1);
    if (t <= k)
      bit = bitget ((0:2^k-1)', k + 1 - t);
    end
    at = sub2ind (size (c.out), state + 1, bit + 1);
    words(:, t) = c.out(at);
    state = c.after(at);
  end
end

function s = pair_digits (pairs)
  s = reshape (dec2bin (pairs, 2)', 1, []);
end

% Every received word of the given number of pairs, one row for each.
function y = all_words (ticks)
  n = (0:4^ticks-1)';
  y = zeros (numel (n), ticks);
  for t = 1:ticks
    y(:, t) = mod (floor (n / 4^(ticks - t)), 4);
  end
end

function v = running (word, received, values)
  v = cumsum (values(differences (word, received) + 1));
end

function [answer, steps, value, record] = stack_decode (c, received, values)
  [N, ticks] = size (received);
  k = ticks - c.m;
  best = zeros (N, 1);
  kept = zeros (N, 1);
  path = state = tick = zeros (N, 1);
  steps = answer = value = zeros (N, 1);
  open = (1:N)';
  record = {};
  while (true)
    [~, at] = max (kept * 1000 + (1:columns (kept)), [], 2);
    if (N == 1)
      [~, order] = sort (kept * 1000 + (1:columns (kept)), 'descend');
      order = order(kept(order) > -Inf);
      items = arrayfun (@(i) sprintf ('%s %d', path_name (path(i), tick(i)), kept(i)), order, 'UniformOutput', false);
      record{end+1} = strjoin (items, ', ');
    end
    spot = sub2ind (size (kept), (1:rows (kept))', at);
    v = kept(spot);
    p = path(spot);
    s = state(spot);
    t = tick(spot);
    done = t == ticks;
    answer(open(done)) = floor (p(done) / 2^c.m);
    value(open(done)) = v(done);
    if (all (done))
      break;
    end
    steps(open(! done)) += 1;
    kept(spot) = -Inf;
    kept = kept(! done, :);
    path = path(! done, :);
    state = state(! done, :);
    tick = tick(! done, :);
    open = open(! done);
    v = v(! done);
    p = p(! done);
    s = s(! done);
    t = t(! done);
    seen = received(sub2ind (size (received), open, t + 1));
    for bit = [1 0]
      at = sub2ind (size (c.out), s + 1, (bit + 1) * ones (size (s)));
      gain = values(ones_in (bitxor (c.out(at), seen)) + 1)(:);
      if (bit == 1)
        gain(t >= k) = -Inf;
      end
      kept = [kept, v + gain];
      path = [path, 2 * p + bit];
      state = [state, c.after(at)];
      tick = [tick, t + 1];
    end
  end
end

function [answer, count, record] = fano_decode (c, received, values, delta)
  ticks = numel (received);
  k = ticks - c.m;
  bits = states = totals = ranks = zeros (1, ticks + 1);
  t = threshold = rank = count = 0;
  record = {};
  wanted = nargout > 2;
  weight = [0 1 1 2];
  while (true)
    s = states(t+1);
    loss = -values(weight(bitxor (c.out(s+1, :), received(t+1)) + 1) + 1);
    order = [0 1];
    if (t >= k)
      order = 0;
    elseif (loss(2) < loss(1))
      order = [1 0];
    end
    count++;
    if (rank < numel (order) && totals(t+1) - loss(order(rank+1)+1) >= threshold)
      bit = order(rank+1);
      t++;
      bits(t) = bit;
      ranks(t) = rank;
      states(t+1) = c.after(s+1, bit+1);
      totals(t+1) = totals(t) - loss(bit+1);
      if (totals(t) < threshold + delta)
        while (threshold + delta <= totals(t+1))
          threshold += delta;
        end
      end
      move = 'forward';
      rank = 0;
    elseif (t && totals(t) >= threshold)
      rank = ranks(t) + 1;
      t--;
      move = 'back';
    else
      threshold -= delta;
      rank = 0;
      move = 'lower';
    end
    if (wanted)
      name = 'root';
      if (t > 0)
        name = char (bits(1:t) + '0');
      end
      record(end+1, :) = {move, name, totals(t+1), threshold};
    end
    if (t == ticks)
      answer = polyval (bits(1:k), 2);
      return;
    end
  end
end

function part_metric (small, received)
  head ('The Fano metric');
  p = 0.045;
  rate = 0.5;
  agree = 1 - rate + log2 (1 - p);
  differ = 1 - rate + log2 (p);
  pairs = [2 * agree, agree + differ, 2 * differ];
  show ('one bit that agrees and one that differs at crossover 0.045', sprintf ('%.3f %.3f', agree, differ));
  show ('pairs with 0, 1 and 2 disagreements', listed ('%.3f', pairs));
  show ('the same in units of the first', listed ('%.2f', pairs / pairs(1)));
  show ('pairs without the bias', listed ('%.3f', pairs - 2 * (1 - rate)));
  words = ended_words (small, 4);
  show ('word sent for 1011', pair_digits (words(12, :)));
  show ('values along 101100', listed ('%d', running (words(12, :), received, [1 -4 -9])));
  show ('values along 000000', listed ('%d', running (words(1, :), received, [1 -4 -9])));
end

function part_stack (small, received)
  head ('The stack algorithm');
  [answer, steps, value, record] = stack_decode (small, received, [1 -4 -9]);
  for i = 1:numel (record)
    show (sprintf ('stack before step %d', i), record{i});
  end
  show ('message, steps and value', sprintf ('%s %d %d', dec2bin (answer, 4), steps, value));
end

function part_fano (small, received)
  head ('The Fano algorithm');
  [~, ~, record] = fano_decode (small, received, [1 -4 -9], 5);
  for i = 1:rows (record)
    show (sprintf ('Fano action %d with step 5', i), sprintf ('%s %s %d %d', record{i, :}));
  end
  for delta = [1 4 5 8]
    [answer, count, record] = fano_decode (small, received, [1 -4 -9], delta);
    lower = sum (strcmp (record(:, 1), 'lower'));
    show (sprintf ('message, moves and lowerings with step %d', delta), ...
          sprintf ('%s %d %d', dec2bin (answer, 4), count - lower, lower));
  end
end

% Counts over every received word, and the distances of every word to every ended word.
function [worse, broken, D, answer, steps, y] = compare (c, k)
  words = ended_words (c, k);
  ticks = k + c.m;
  y = all_words (ticks);
  N = rows (y);
  D = zeros (N, 2^k);
  V = zeros (N, ticks, 2^k);
  values = [1 -4 -9];
  for u = 1:2^k
    differ = differences (y, words(u, :));
    D(:, u) = sum (differ, 2);
    V(:, :, u) = cumsum (values(differ + 1), 2);
  end
  [answer, steps] = stack_decode (c, y, values);
  worse = sum (D(sub2ind (size (D), (1:N)', answer + 1)) > min (D, [], 2));
  broken = 0;
  for a = 0:2^k-1
    mine = answer == a;
    for u = [0:a-1, a+1:2^k-1]
      split = k - floor (log2 (bitxor (a, u)));
      broken += sum (min (V(mine, split:end, a+1), [], 2) < min (V(mine, split:end, u+1), [], 2));
    end
  end
end

function part_compare (small)
  head ('Against maximum likelihood');
  [worse, broken, D, answer, steps, y] = compare (small, 4);
  show ('small code, words with a longer distance than the best, of 4,096', sprintf ('%d', worse));
  show ('small code, rivals with a higher lowest value', sprintf ('%d', broken));
  counts = zeros (1, 4);
  deltas = [1 4 5 10];
  best = min (D, [], 2);
  for i = 1:4
    for n = 1:rows (y)
      counts(i) += D(n, fano_decode (small, y(n, :), [1 -4 -9], deltas(i)) + 1) > best(n);
    end
  end
  show ('small code, Fano answers that are worse with steps 1, 4, 5 and 10', listed ('%d', counts));
  show ('small code, fewest and most steps', sprintf ('%d %d', min (steps), max (steps)));
  p = 0.045;
  chance = p.^D .* (1 - p).^(12 - D) / 16;
  sent = repmat (0:15, rows (y), 1);
  wrong = ones_in (bitxor (sent, repmat (answer, 1, 16)));
  show ('small code, exact mean steps, word error rate and wrong bits per word', ...
        sprintf ('%.4f %.6f %.6f', sum (sum (chance, 2) .* steps), sum ((chance .* (wrong > 0))(:)), sum ((chance .* wrong)(:))));
  [~, plain] = stack_decode (small, y, [0 -1 -2]);
  show ('small code, exact mean steps with the distance alone', sprintf ('%.4f', sum (sum (chance, 2) .* plain)));
  c = code (16, 29, 4);
  [worse, broken] = compare (c, 4);
  show ('systematic code, words with a longer distance than the best, of 65,536', sprintf ('%d', worse));
  show ('systematic code, rivals with a higher lowest value', sprintf ('%d', broken));
  received = [0 1 1 0 1 0 0 0];
  [answer, steps] = stack_decode (c, received, [1 -4 -9]);
  show ('systematic code, answer and steps for 00 01 01 00 01 00 00 00', sprintf ('%s %d', dec2bin (answer, 4), steps));
  words = ended_words (c, 4);
  [d, order] = sort (sum (differences (words, received), 2));
  show ('systematic code, two smallest distances', ...
        sprintf ('%s %d %s %d', dec2bin (order(1) - 1, 4), d(1), dec2bin (order(2) - 1, 4), d(2)));
  for u = [8 5]
    show (sprintf ('systematic code, word of %s', dec2bin (u, 4)), pair_digits (words(u+1, :)));
    show (sprintf ('systematic code, values along %s', dec2bin (u, 4)), ...
          listed ('%d', running (words(u+1, :), received, [1 -4 -9])));
  end
end

function r = cutoff_hard (p)
  r = 1 - log2 (1 + 2 * sqrt (p * (1 - p)));
end

function r = cutoff_soft (ratio)
  r = 1 - log2 (1 + exp (-ratio));
end

function x = bisect (f, low, high)
  for i = 1:200
    x = (low + high) / 2;
    if (f (x) < 0)
      low = x;
    else
      high = x;
    end
  end
  x = (low + high) / 2;
end

function p = crossover (ratio)
  p = 0.5 * erfc (sqrt (ratio));
end

function d = decibels (x)
  d = 10 * log10 (x);
end

function g = gap (rho, p, rate)
  s = 1 / (1 + rho);
  g = rate - (rho - (1 + rho) * log2 (p^s + (1 - p)^s)) / rho;
end

function rho = tail_exponent (p)
  rho = bisect (@(x) gap (x, p, 0.5), 1e-6, 50);
end

% The chance that the right path falls to the level or below within depth branches.
function hit = reach (level, p, depth)
  law = [(1 - p)^2, 2 * p * (1 - p), p^2];
  agree = 0.5 + log2 (1 - p);
  differ = 0.5 + log2 (p);
  chance = 1;
  hit = 0;
  for j = 1:depth
    chance = conv (chance, law);
    d = 0:2*j;
    low = (2 * j - d) * agree + d * differ <= level + 1e-9;
    hit += sum (chance(low));
    chance(low) = 0;
  end
end

function total = union_sum (p, depth)
  agree = 0.5 + log2 (1 - p);
  differ = 0.5 + log2 (p);
  total = 0;
  for l = 1:depth
    for d = 0:2*l
      total += 2^(l - 1) * nchoosek (2 * l, d) / 4^l * reach ((2 * l - d) * agree + d * differ, p, depth);
    end
  end
end

function part_cutoff ()
  head ('The cutoff rate');
  edge = bisect (@(p) 0.5 - cutoff_hard (p), 1e-6, 0.4);
  show ('crossover with cutoff rate one half', sprintf ('%.4f', edge));
  show ('cutoff rate at crossover 0.045', sprintf ('%.3f', cutoff_hard (0.045)));
  hard = bisect (@(x) cutoff_hard (crossover (x)) - 0.5, 0.01, 10);
  soft = bisect (@(x) cutoff_soft (x) - 0.5, 0.01, 10);
  both = decibels (2 * [hard soft]);
  show ('decibels of Eb/N0 where the cutoff rate is one half, hard and soft', listed ('%.2f', both));
  show ('decibels above the capacity limits 1.77 and 0.19', listed ('%.2f', both - [1.77 0.19]));
  show ('exact soft ratio, -ln(sqrt 2 - 1)', sprintf ('%.4f %.4f', -log (sqrt (2) - 1), soft));
  for p = [0.01 0.02]
    r0 = cutoff_hard (p);
    right = 2^((1 - 2 * r0) / 2);
    show (sprintf ('cutoff rate, right factor and bound at crossover %g', p), ...
          sprintf ('%.3f %.3f %.1f', r0, right, 0.5 * (right / (1 - right))^2));
    show (sprintf ('sum over 24 branches at crossover %g', p), sprintf ('%.2f', union_sum (p, 24)));
  end
  show ('tail exponents at crossover 0.03, 0.045 and 0.06', listed ('%.2f', arrayfun (@tail_exponent, [0.03 0.045 0.06])));
end

% One row for each pattern of channel errors, one column for each tick.
function s = syndrome (message, parities, taps, ticks)
  N = max (rows (message), rows (parities));
  s = zeros (N, ticks);
  n = min (ticks, columns (parities));
  s(:, 1:n) = parities(:, 1:n);
  for a = taps
    n = min (ticks - a, columns (message));
    s(:, a+1:a+n) += message(:, 1:n);
  end
  s = mod (s, 2);
end

function [left, failing] = threshold_decode (message, parities, taps, feedback)
  ticks = columns (message);
  s = syndrome (message, parities, taps, ticks + max (taps));
  left = message;
  failing = zeros (size (message));
  for t = 1:ticks
    failing(:, t) = sum (s(:, t + taps), 2);
    flip = 2 * failing(:, t) > numel (taps);
    left(:, t) = xor (left(:, t), flip);
    if (feedback)
      s(:, t + taps) = xor (s(:, t + taps), flip);
    end
  end
end

% Every pattern with the given number of errors on the given number of ticks.
function [message, parities, stream] = placed (weight, ticks)
  if (weight == 0)
    stream = zeros (1, 2 * ticks);
  else
    places = nchoosek (1:2*ticks, weight);
    N = rows (places);
    stream = zeros (N, 2 * ticks);
    stream(sub2ind (size (stream), repmat ((1:N)', 1, weight), places)) = 1;
  end
  message = stream(:, 1:2:end);
  parities = stream(:, 2:2:end);
end

function yes = spaced (taps)
  d = nonzeros (taps(:)' - taps(:))(:);
  d = d(d > 0);
  yes = numel (unique (d)) == numel (d);
end

% The number of times each position other than message bit 0 stands in the checks on that bit.
function n = position_counts (taps, feedback)
  places = [];
  for a = taps
    b = taps(taps != a);
    if (feedback)
      b = b(b < a);
    end
    places = [places, 2 * (a - b), 2 * a + 1];
  end
  n = accumarray (places(:) + 100, 1);
  n = n(n > 0);
end

function part_threshold (taps)
  head ('Threshold decoding');
  d = taps' - taps;
  show ('differences of the taps', listed ('%d', sort (d(d > 0))));
  total = good = agree = 0;
  smallest = Inf;
  for n = 1:255
    set = [0, find(bitget (n, 1:8))];
    total++;
    yes = spaced (set);
    good += yes;
    if (yes && numel (set) == 4)
      smallest = min (smallest, max (set));
    end
    agree += yes == all (position_counts (set, true) == 1);
    agree += yes == all (position_counts (set, false) == 1);
  end
  show ('tap sets up to memory 8, with distinct differences, tests that agree', sprintf ('%d %d %d', total, good, agree));
  show ('smallest memory with four taps', sprintf ('%d', smallest));
  show ('positions in the checks, with feedback and without', ...
        sprintf ('%d %d', 1 + numel (position_counts (taps, true)), 1 + numel (position_counts (taps, false))));
  wrong = cases = zeros (1, 4);
  for weight = 0:3
    [message, parities] = placed (weight, 7);
    left = threshold_decode (message, parities, taps, true);
    wrong(weight+1) = sum (left(:, 1));
    cases(weight+1) = rows (left);
  end
  show ('first bit wrong after 0, 1 or 2 errors, of cases', sprintf ('%d %d', sum (wrong(1:3)), sum (cases(1:3))));
  show ('first bit wrong after 3 errors, of cases', sprintf ('%d %d', wrong(4), cases(4)));
  n = bad = 0;
  for weight = 0:5
    [message, parities, stream] = placed (weight, 12);
    crowd = zeros (rows (stream), 1);
    for t = 0:11
      crowd = max (crowd, sum (stream(:, 2*t+1:min (2*t+14, 24)), 2));
    end
    fine = crowd <= 2;
    left = threshold_decode (message(fine, :), parities(fine, :), taps, true);
    n += sum (fine);
    bad += sum (any (left, 2));
  end
  show ('patterns on 12 ticks with at most 2 errors in 7 ticks, wrong', sprintf ('%d %d', n, bad));
  message = [ones(512, 1), dec2bin(0:511, 9) - '0'];
  weights = sum (message, 2) + sum (syndrome (message, zeros (512, 1), taps, 16), 2);
  show ('smallest weight over 512 messages', sprintf ('%d', min (weights)));
  message = parities = zeros (1, 12);
  parities(1) = 1;
  message([3 4]) = 1;
  show ('syndrome of the example', char (syndrome (message, parities, taps, 12) + '0'));
  names = {'with', 'without'};
  for i = 1:2
    [left, failing] = threshold_decode (message, parities, taps, i == 1);
    show (sprintf ('failing checks %s feedback', names{i}), listed ('%d', failing(1:8)));
    show (sprintf ('message bits wrong %s feedback', names{i}), listed ('%d', find (left) - 1));
  end
end

function [cases, bad] = two_bursts (spread, guard, taps)
  n = 2 * spread;
  shapes = [ones(2^(n-1), 1), dec2bin(0:2^(n-1)-1, n - 1) - '0'];
  M = rows (shapes);
  first = repmat (fliplr (shapes), M, 1);
  second = kron (shapes, ones (M, 1));
  cases = bad = 0;
  for phase = 0:1
    stream = [zeros(M^2, phase), first, zeros(M^2, guard), second];
    stream = [stream, zeros(M^2, mod (columns (stream), 2))];
    left = threshold_decode (stream(:, 1:2:end), stream(:, 2:2:end), spread * taps, true);
    cases += M^2;
    bad += sum (any (left, 2));
  end
end

function part_burst (taps)
  head ('Bursts');
  for spread = 1:3
    guard = 12 * spread;
    [cases, short] = two_bursts (spread, guard - 1, taps);
    wrong = 0;
    for extra = 0:2
      [~, bad] = two_bursts (spread, guard + extra, taps);
      wrong += bad;
    end
    show (sprintf ('spread %d, burst, guard, pairs, wrong at the guard or 1 or 2 more, wrong at one less', spread), ...
          sprintf ('%d %d %d %d %d', 2 * spread, guard, cases, wrong, short));
  end
  show ('smallest guard over burst at rate 1/2', sprintf ('%.0f', 1.5 / 0.5));
  show ('smallest guard over burst at rate 3/4', sprintf ('%.0f', 1.75 / 0.25));
end

function table = records (name)
  rows = strsplit (strtrim (fileread (data_file (name))), "\n");
  table = [];
  for i = 1:numel (rows)
    if (rows{i}(1) != '#')
      table(end+1, :) = sscanf (rows{i}, '%f')';
    end
  end
end

function part_simulation ()
  head ('The simulated work');
  ticks = 256 + 31;
  levels = [300 400 600 1000 1500 2000 3000 5000 7000 10000 15000 20000 30000 50000 70000 100000];
  show ('states of a memory of 31', commas (2^31));
  show ('decibels lost to the tail', sprintf ('%.2f', decibels (2 * ticks / 512)));
  table = records ('work.txt');
  for i = 1:rows (table)
    row = table(i, :);
    p = row(1);
    frames = row(2);
    over = @(n) row(7 + find (levels == n));
    name = sprintf ('crossover %g', p);
    ratio = bisect (@(x) p - crossover (x), 0.01, 20);
    show ([name ', decibels with the tail'], sprintf ('%.2f', decibels (ratio * 2 * ticks / 256)));
    show ([name ', frames, message bits, given up, wrong'], ...
          sprintf ('%s %s %s %d', commas (frames), commas (256 * frames), commas (row(4)), row(5)));
    show ([name ', measured crossover'], sprintf ('%.4f', row(3) / (2 * ticks * frames)));
    show ([name ', mean steps per tick, with 100,000 for a word given up'], sprintf ('%.2f', row(7) / frames / ticks));
    show ([name ', share of words over 1,000 and 10,000 steps'], sprintf ('%.2g %.2g', over (1000) / frames, over (10000) / frames));
    show ([name ', slope from 2,000 to 20,000 steps and exponent'], ...
          sprintf ('%.2f %.2f', log10 (over (2000) / over (20000)), tail_exponent (p)));
  end
  names = {'biased', 'unbiased'};
  for i = 1:2
    row = records ([names{i} '.txt'])(1, :);
    show (sprintf ('40 message bits, %s, words, given up, wrong, mean steps', names{i}), ...
          sprintf ('%s %s %d %s', commas (row(2)), commas (row(4)), row(5), commas (round (row(7) / row(2)))));
  end
  row = records ('small.txt')(1, :);
  show ('small run, words, given up', sprintf ('%s %d', commas (row(2)), row(4)));
  show ('small run, mean steps, word error rate and wrong bits per word', ...
        sprintf ('%.4f %.6f %.6f', row(7) / row(2), row(5) / row(2), row(6) / row(2)));
end

function main ()
  global STATED USED
  read_stated ();
  small = code (5, 7, 2);
  received = [2 1 0 2 0 3];
  taps = [0 1 4 6];
  part_metric (small, received);
  part_stack (small, received);
  part_fano (small, received);
  part_compare (small);
  part_cutoff ();
  part_threshold (taps);
  part_burst (taps);
  part_simulation ();
  unused = setdiff (keys (STATED), USED);
  if (! isempty (unused))
    printf ('stated but never computed: %s\n', strjoin (unused, ', '));
    exit (1);
  end
  printf ('All chapter 85 numbers reproduced.\n');
end

main ();
