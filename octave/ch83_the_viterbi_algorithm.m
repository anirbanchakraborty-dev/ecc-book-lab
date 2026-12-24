% Reproduce the numbers in chapter 83 of Error Correction Coding, "The Viterbi Algorithm".
%
%   octave --no-window-system --norc --quiet octave/ch83_the_viterbi_algorithm.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge packages. It is the Octave twin of
% python/ch83_the_viterbi_algorithm.py and prints the same lines, which tools/compare-routes.sh checks.
%
% A code is a structure with its two generators, whose bits are the masks of m + 1 taps, newest message bit
% first, and its memory m. A state is a number of m bits, newest bit first, and column s + 1 of a table
% belongs to state s. Words, messages and received values are the rows of matrices, and the decoder works
% on all rows at once. A received value counts for a 0 when it is positive and for a 1 when it is negative,
% and a branch pays the magnitude of every value that it contradicts.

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

function s = metrics_text (form, values)
  cells = arrayfun (@(v) sprintf (form, v), values(:).', 'UniformOutput', false);
  cells(isinf (values)) = {'-'};
  s = strjoin (cells, ' ');
end

function s = digits (bits)
  s = char (bits(:).' + '0');
end

function s = paired (bits)
  s = strjoin (cellstr (reshape (digits (bits), 2, [])')', ' ');
end

function s = state_name (state)
  s = digits (bitget (state, 2:-1:1));
end

function c = code (g1, g2, m)
  c.g1 = g1;
  c.g2 = g2;
  c.m = m;
end

function [a, b, next] = tick (state, bit, c)
  register = bit * 2^c.m + state;
  a = mod (sum (bitget (bitand (register, c.g1), 1:c.m+1)), 2);
  b = mod (sum (bitget (bitand (register, c.g2), 1:c.m+1)), 2);
  next = floor (register / 2);
end

function words = encode (messages, c)
  k = columns (messages);
  words = zeros (rows (messages), 2 * (k + c.m));
  input = [zeros(rows (messages), c.m), messages, zeros(rows (messages), c.m)];
  tap1 = bitget (c.g1, 1:c.m+1);
  tap2 = bitget (c.g2, 1:c.m+1);
  for t = 1:k+c.m
    words(:, 2*t-1) = mod (input(:, t:t+c.m) * tap1', 2);
    words(:, 2*t) = mod (input(:, t:t+c.m) * tap2', 2);
  end
end

function M = messages (k)
  r = (0:2^k-1)';
  M = zeros (2^k, k);
  for i = 1:k
    M(:, i) = bitget (r, k + 1 - i);
  end
end

function y = pulses (bits)
  y = 1 - 2 * bits;
end

function word = flipped (word, places)
  word(places + 1) = 1 - word(places + 1);
end

function D = prices (words, values)
  % metric of every word, a column for each word and a row for each row of values
  D = zeros (rows (values), rows (words));
  for w = 1:rows (words)
    against = (values < 0) ~= (words(w, :) == 1);
    D(:, w) = sum (abs (values) .* against, 2);
  end
end

function [table, kept, met, work] = viterbi (values, c, k)
  % metrics, dropped bits and candidates of every row of values, and the work for one row
  m = c.m;
  size1 = 2^m;
  n = rows (values);
  ticks = columns (values) / 2;
  table = Inf (n, size1, ticks + 1);
  table(:, 1, 1) = 0;
  kept = zeros (n, size1, ticks);
  met = Inf (n, size1, 2, ticks);
  work = [1, 0, 0];
  pair = zeros (size1, 2, 2);
  for state = 0:size1-1
    for x = 0:1
      before = mod (2 * state + x, size1);
      [a, b] = tick (before, floor (state / 2^(m-1)), c);
      pair(state+1, x+1, :) = [a, b];
    end
  end
  reached = false (1, size1);
  reached(1) = true;
  for t = 1:ticks
    after = false (1, size1);
    y = values(:, 2*t-1:2*t);
    pay = zeros (n, 2, 2);
    for a = 0:1
      for b = 0:1
        pay(:, a+1, b+1) = abs (y(:, 1)) .* ((y(:, 1) < 0) ~= a) + abs (y(:, 2)) .* ((y(:, 2) < 0) ~= b);
      end
    end
    top = size1 - 1;
    if (t > k)
      top = size1 / 2 - 1;
    end
    for state = 0:top
      first = mod (2 * state, size1) + 1;
      live = reached(first:first+1);
      if (! any (live))
        continue;
      end
      after(state+1) = true;
      for x = find (live)
        total = table(:, first + x - 1, t) + pay(:, pair(state+1, x, 1) + 1, pair(state+1, x, 2) + 1);
        met(:, state+1, x, t) = total;
      end
      one = met(:, state+1, 2, t) < met(:, state+1, 1, t);
      kept(:, state+1, t) = one;
      table(:, state+1, t+1) = min (met(:, state+1, 1, t), met(:, state+1, 2, t));
      work += [1, sum(live), all(live)];
    end
    reached = after;
  end
end

function [bits, states] = trace (kept, state, m)
  % the bits and the states of the survivors that end in the given states, one for each row
  [n, size1, ticks] = size (kept);
  bits = zeros (n, ticks);
  states = zeros (n, ticks + 1);
  states(:, ticks+1) = state;
  for t = ticks:-1:1
    here = states(:, t+1);
    bits(:, t) = floor (here / 2^(m-1));
    drop = kept(sub2ind (size (kept), (1:n)', here + 1, t * ones (n, 1)));
    states(:, t) = mod (2 * here + drop, size1);
  end
end

function [answer, best] = decode (values, c, k)
  [table, kept] = viterbi (values, c, k);
  bits = trace (kept, 0, c.m);
  answer = bits(:, 1:k);
  best = table(:, 1, end);
end

function r = number (messages)
  r = messages * 2 .^ (columns (messages)-1:-1:0)';
end

function show_table (name, values, places, stated)
  table = viterbi (values, code (5, 7, 2), 4);
  for t = 1:columns (stated)
    show (sprintf ('%s, metrics of 00 01 10 11 at time %d', name, t - 1), ...
          metrics_text (sprintf ('%%.%df', places), table(1, :, t)), stated{t});
  end
end

function q = q_function (x)
  q = erfc (x / sqrt (2)) / 2;
end

function P = pair_error (w, p)
  i = ceil (w / 2):w;
  P = sum (exp (gammaln (w + 1) - gammaln (i + 1) - gammaln (w - i + 1)) .* p .^ i .* (1 - p) .^ (w - i));
end

function s = snr (decibels)
  s = 10 ^ (decibels / 10);
end

function P = pairwise (label, w, rate, decibels)
  if (strcmp (label, 'soft'))
    P = q_function (sqrt (2 * w * rate * snr (decibels)));
  else
    P = pair_error (w, q_function (sqrt (2 * rate * snr (decibels))));
  end
end

function [event, bit, first] = bounds (spectrum, label, rate, decibels)
  each = zeros (1, columns (spectrum));
  for w = 1:columns (spectrum) - 1
    each(w+1) = pairwise (label, w, rate, decibels);
  end
  event = sum (spectrum(1, :) .* each);
  bit = sum (spectrum(2, :) .* each);
  at = find (spectrum(1, :), 1);
  first = spectrum(2, at) * each(at);
end

function [soft, p, hard] = limits (growth)
  z = 1 / growth;
  p = (1 - sqrt (1 - z * z)) / 2;
  low = 0;
  high = 10;
  for i = 1:100
    middle = (low + high) / 2;
    if (q_function (middle) > p)
      low = middle;
    else
      high = middle;
    end
  end
  soft = 10 * log10 (2 * log (growth));
  hard = 20 * log10 (low);
end

function spectrum = first_returns (c, top)
  % numbers of detours by weight, and the message ones on them
  size1 = 2^c.m;
  [a, b, start] = tick (0, 1, c);
  count = zeros (size1, top + 1);
  count(start+1, a+b+1) = 1;
  ones1 = count;
  spectrum = zeros (2, top + 1);
  weight = zeros (size1, 2);
  next = weight;
  for s = 0:size1-1
    for bit = 0:1
      [a, b, next(s+1, bit+1)] = tick (s, bit, c);
      weight(s+1, bit+1) = a + b;
    end
  end
  while (any (count(:)))
    after = zeros (size1, top + 1);
    after1 = after;
    for s = find (any (count, 2))'
      for bit = 1:2
        w = weight(s, bit);
        new = [zeros(1, w), count(s, 1:top+1-w)];
        new1 = [zeros(1, w), ones1(s, 1:top+1-w)] + (bit - 1) * new;
        n = next(s, bit) + 1;
        if (n == 1)
          spectrum += [new; new1];
        else
          after(n, :) += new;
          after1(n, :) += new1;
        end
      end
    end
    count = after;
    ones1 = after1;
  end
end

function R = records (name)
  % rows of decibels, words, flips, four counts of the hard decoder and four of the soft one
  file = fullfile (fileparts (mfilename ('fullpath')), '..', 'data', 'ch83', [name '.txt']);
  lines = strsplit (strtrim (fileread (file)), "\n");
  R = zeros (numel (lines) - 1, 11);
  for i = 2:numel (lines)
    R(i-1, :) = sscanf (lines{i}, '%f')';
  end
end

function c = counts_of (row, label)
  if (strcmp (label, 'hard'))
    c = row(4:7);
  else
    c = row(8:11);
  end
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

function by_hand (small, book)
  head ('a received word with two errors');
  sent = encode ([1 0 1 1], small);
  received = flipped (sent, [1 8]);
  show ('sent', paired (sent), '11 01 00 10 10 11');
  show ('received', paired (received), '10 01 00 10 00 11');
  apart = prices (book, pulses (received));
  show ('distances of the 16 ended words, messages 0000 to 1111', listed ('%d', apart), ...
        '5 4 10 5 6 5 7 6 6 5 7 2 7 6 8 7');
  show ('bits compared one word at a time', sprintf ('%d', 16 * 12), '192');
  show ('decimal digits of 2^1000', sprintf ('%d', floor (1000 * log10 (2)) + 1), '302');

  head ('the algorithm by hand');
  show_table ('hard', pulses (received), 0, ...
              {'0 - - -', '1 - 1 -', '2 1 2 3', '2 3 1 3', '3 3 3 1', '3 2 - -', '2 - - -'});
  [table, kept, met, work] = viterbi (pulses (received), small, 4);
  stated = {'1 / - / 1 / -', '2 / 1 / 2 / 3', '2 3 / 3 4 / 4 1 / 3 4', '3 4 / 3 3 / 3 4 / 1 5', ...
            '3 5 / 4 2 / - / -', '5 2 / - / - / -'};
  for t = 1:6
    cells = cell (1, 4);
    for s = 1:4
      two = squeeze (met(1, s, :, t));
      two = two(isfinite (two));
      if (isempty (two))
        cells{s} = '-';
      else
        cells{s} = listed ('%d', two);
      end
    end
    show (sprintf ('candidates at time %d', t), strjoin (cells, ' / '), stated{t});
  end
  [bits, states] = trace (kept, 0, 2);
  names = arrayfun (@state_name, states, 'UniformOutput', false);
  show ('states of the survivor of 00 at time 6', strjoin (names, ' '), '00 10 01 10 11 01 00');
  show ('its bits', digits (bits), '101100');
  show ('states, branches, comparisons', listed ('%d', work), '18 28 11');

  head ('three errors');
  three = flipped (received, 0);
  show ('received', paired (three), '00 01 00 10 00 11');
  apart = prices (book, pulses (three));
  near = find (apart == min (apart)) - 1;
  names = arrayfun (@(r) digits (bitget (r, 4:-1:1)), near, 'UniformOutput', false);
  show ('least distance and the messages at it', sprintf ('%d: %s', min (apart), strjoin (names, ' ')), ...
        '3: 0001 1011');
  show ('answer', digits (decode (pulses (three), small, 4)), '0001');

  head ('hard and soft decisions');
  soft = [-0.9, -1.1, -0.2, -1.3, 0.8, -0.1, -1.2, -0.3, -0.7, 1.0, -1.1, -0.8];
  signs = double (soft < 0);
  show ('signs', paired (signs), '11 11 01 11 10 11');
  show ('ended word of 1111', paired (encode ([1 1 1 1], small)), '11 10 01 01 10 11');
  pairs = encode ([1 0 1 1; 1 1 1 1], small);
  [answer, best] = decode (pulses (signs), small, 4);
  show ('hard answer and metric', sprintf ('%s %.1f', digits (answer), best), '1111 2.0');
  show ('hard metrics of 1011 and 1111', listed ('%.1f', prices (pairs, pulses (signs))), '3.0 2.0');
  [answer, best] = decode (soft, small, 4);
  show ('soft answer and metric', sprintf ('%s %.1f', digits (answer), best), '1011 0.6');
  show ('soft metrics of 1011 and 1111', listed ('%.1f', prices (pairs, soft)), '0.6 2.5');
  show_table ('soft', soft, 1, {'0.0 - - -', '2.0 - 0.0 -', '3.5 0.2 2.0 1.3', '1.0 2.0 0.3 1.3', ...
                                '2.0 1.5 1.0 0.6', '2.5 0.6 - -', '0.6 - - -'});

  head ('the word of the exercise');
  word = flipped (encode ([0 1 1 0], small), [3 6]);
  show ('received', paired (word), '00 10 10 00 11 00');
  show_table ('exercise', pulses (word), 0, ...
              {'0 - - -', '0 - 2 -', '1 4 1 2', '2 2 2 1', '2 2 2 2', '2 3 - -', '2 - - -'});
  [answer, best] = decode (pulses (word), small, 4);
  show ('answer and distance', sprintf ('%s %d', digits (answer), best), '0110 2');
end

function brute_force (small, seven, book)
  head ('against brute force');
  all1 = pulses (messages (12));
  D = prices (book, all1);
  best = min (D, [], 2);
  [answer, found] = decode (all1, small, 4);
  chosen = D(sub2ind (size (D), (1:4096)', number (answer) + 1));
  show ('received words whose metric is the least distance', sprintf ('%d', sum (found == best)), '4096');
  show ('received words decoded to a nearest word', sprintf ('%d', sum (chosen == best)), '4096');
  show ('received words with a single nearest word', sprintf ('%d', sum (sum (D == best, 2) == 1)), '2800');
  show ('received words within distance 2 of an ended word', sprintf ('%d', sum (best <= 2)), '1264');
  x = 83;
  labels = {'5 and 7, 4 message bits', '171 and 133, 6 message bits'};
  codes = {small, seven};
  sizes = [4 6];
  for i = 1:2
    c = codes{i};
    k = sizes(i);
    n = 2 * (k + c.m);
    values = zeros (n, 200);
    for j = 1:numel (values)
      x = mod (48271 * x, 2^31 - 1);
      values(j) = mod (x, 2001) - 1000;
    end
    D = prices (encode (messages (k), c), values');
    best = min (D, [], 2);
    [answer, found] = decode (values', c, k);
    chosen = D(sub2ind (size (D), (1:200)', number (answer) + 1));
    show (sprintf ('200 words of scattered values, %s, metric as by brute force', labels{i}), ...
          sprintf ('%d', sum (found == best & chosen == best)), '200');
  end
end

function cost (small, seven)
  head ('the cost of a block');
  codes = {small, small, seven};
  sizes = [4 1000 1000];
  stated = {'18 28 11', '4002 7996 3995', '63806 127484 63679'};
  for i = 1:3
    [~, ~, ~, work] = viterbi (ones (1, 2 * (sizes(i) + codes{i}.m)), codes{i}, sizes(i));
    show (sprintf ('m = %d, k = %d: states, branches, comparisons counted', codes{i}.m, sizes(i)), ...
          listed ('%d', work), stated{i});
  end
  ms = [2 6 8 14 8];
  ks = [1000 1000 1000 1000 100];
  stated = {'4002 7996 3995', '63806 127484 63679', '254718 508924 254207', ...
            '16203774 32374780 16171007', '24318 48124 23807'};
  for i = 1:5
    m = ms(i);
    k = ks(i);
    form = [(k-m+3) * 2^m - 2, (k-m+2) * 2^(m+1) - 4, (k-m+1) * 2^m - 1];
    show (sprintf ('m = %d, k = %d: by the formulas', m, k), listed ('%d', form), stated{i});
  end
  show ('decisions of 64 states over 1,006 ticks', sprintf ('%d', 64 * 1006), '64384');
end

function small_channel (small, book)
  head ('four message bits at p = 0.1, exactly');
  p = 0.1;
  M = messages (4);
  all1 = pulses (messages (12));
  D = prices (book, all1);
  W = p .^ D .* (1 - p) .^ (12 - D) / 16;
  answer = decode (all1, small, 4);
  one = W * M;
  zero = W * (1 - M);
  ended = sum (zero .* answer + one .* (1 - answer));
  mapped = sum (min (zero, one));
  choice = one > zero * (1 + 1e-9);
  total = sum (W(:));
  lost = total - sum (W(sub2ind (size (W), (1:4096)', number (answer) + 1)));
  lost_map = total - sum (W(sub2ind (size (W), (1:4096)', number (choice) + 1)));
  short = pulses (messages (8));
  D8 = prices (book(:, 1:8), short);
  W8 = p .^ D8 .* (1 - p) .^ (8 - D8) / 16;
  [table, kept] = viterbi (short, small, 4);
  [~, state] = min (table(:, :, end), [], 2);
  bits = trace (kept, state - 1, 2);
  bare = sum ((W8 * (1 - M)) .* bits + (W8 * M) .* (1 - bits));
  show ('wrong bits 1 to 4 with the tail', listed ('%.4f', ended), '0.0212 0.0253 0.0254 0.0216');
  show ('wrong bits 1 to 4 without it', listed ('%.4f', bare), '0.0487 0.0600 0.0804 0.1498');
  show ('Viterbi, wrong messages and wrong bits', listed ('%.4f', [lost, sum(ended) / 4]), '0.0561 0.0234');
  show ('bit by bit, wrong messages and wrong bits', listed ('%.4f', [lost_map, sum(mapped) / 4]), ...
        '0.0652 0.0223');

  head ('the simulation against the exact rate');
  row = records ('short');
  p = q_function (sqrt (2 / 3 * snr (row(1))));
  W = p .^ D .* (1 - p) .^ (12 - D) / 16;
  rate = sum (sum ((W * (1 - M)) .* answer + (W * M) .* (1 - answer))) / 4;
  [got, half] = interval (counts_of (row, 'hard'), row(2), 4);
  show ('exact bit error rate, simulated, half interval', listed ('%.5f', [rate, got, half]), ...
        '0.02331 0.02330 0.00010');
end

function performance (small, seven)
  head ('terms by hand');
  weights = [10 12 14 16];
  counts = [11 38 193 1331];
  terms = arrayfun (@(w, a) a * pairwise ('soft', w, 1000 / 2012, 4), weights, counts);
  show ('171 and 133, soft, 4 dB, event terms of weights 10 to 16', listed ('%.2e', terms), ...
        '3.20e-06 8.37e-07 3.25e-07 1.73e-07');
  terms = arrayfun (@(w, a) a * pairwise ('soft', w, 1000 / 2004, 5), 5:8, [1 4 12 32]);
  show ('5 and 7, soft, 5 dB, bit terms of weights 5 to 8', listed ('%.2e', terms), ...
        '3.56e-05 2.70e-05 1.56e-05 8.07e-06');
  half = pair_error (6, 0.1) - 0.5 * 20 * 0.1^3 * 0.9^3;
  show ('p = 0.1, five bits, six bits, six bits with ties split', ...
        listed ('%.5f', [pair_error(5, 0.1), pair_error(6, 0.1), half]), '0.00856 0.01585 0.00856');
  show ('no coding at 0 dB', sprintf ('%.4f', q_function (sqrt (2))), '0.0786');

  head ('where the bounds diverge');
  top = 200;
  names = {'small', 'seven'};
  codes = {small, seven};
  stated = {'2.0000 1.42 0.0670 3.51', '2.3876 2.41 0.0460 4.53'};
  for i = 1:2
    spectra.(names{i}) = first_returns (codes{i}, top);
    growth = sqrt (spectra.(names{i})(1, top+1) / spectra.(names{i})(1, top-1));
    [soft, p, hard] = limits (growth);
    show (sprintf ('%s: growth per weight, soft limit in dB, hard limit as p and in dB', names{i}), ...
          sprintf ('%.4f %.2f %.4f %.2f', growth, soft, p, hard), stated{i});
  end
  a = spectra.seven(1, :);
  show ('seven: detours of odd weight, growth for two units of weight', ...
        sprintf ('%d %.2f', sum (a(2:2:end)), a(top+1) / a(top-1)), '0 5.70');
  z = exp (-0.5 * snr (6));
  [event, bit, first] = bounds (spectra.small, 'soft', 0.5, 6);
  show ('small, soft, 6 dB, rate 1/2: closed form and sum of the bit bound', ...
        sprintf ('%.1e %.1e', 0.5 * z^5 / (1 - 2 * z)^2, bit), '4.5e-05 7.3e-06');

  head ('bounds beside the simulations, 1,000 message bits');
  stated = {'0.009', '0.026'};
  for i = 1:2
    show (sprintf ('%s: loss of the tail in dB', names{i}), ...
          sprintf ('%.3f', 10 * log10 ((1000 + codes{i}.m) / 1000)), stated{i});
  end
  table = {
    'small', 'soft', 2, '4.92e-03 1.84e-02', '9.94e-01 1.84e+01', '1.43e-02 4.9e-05', '1.55e-01 2.46e-03';
    'small', 'soft', 4, '3.43e-04 4.27e-04', '2.91e-01 4.27e-01', '6.43e-04 2.6e-06', '9.22e-04 2.00e-04';
    'small', 'soft', 6, '5.44e-06 5.56e-06', '5.43e-03 5.56e-03', '7.17e-06 2.1e-07', '7.46e-06 4.15e-06';
    'small', 'hard', 4, '4.13e-03 3.85e-02', '9.87e-01 3.85e+01', '1.16e-02 1.3e-05', '4.05e-01 1.67e-03';
    'small', 'hard', 6, '3.22e-04 8.65e-04', '2.76e-01 8.65e-01', '6.61e-04 2.6e-06', '2.38e-03 1.19e-04';
    'seven', 'soft', 3, '7.07e-05 1.25e-04', '6.83e-02 1.25e-01', '3.83e-04 3.4e-06', '1.01e-03 1.52e-04';
    'seven', 'soft', 4, '4.09e-06 4.67e-06', '4.08e-03 4.67e-03', '1.72e-05 6.0e-07', '2.06e-05 1.05e-05';
    'seven', 'soft', 5, '1.29e-07 1.33e-07', '1.29e-04 1.33e-04', '4.99e-07 6.9e-08', '4.91e-07 3.71e-07';
    'seven', 'hard', 5, '1.12e-04 6.19e-04', '1.06e-01 6.19e-01', '5.79e-04 2.9e-06', '6.11e-03 6.21e-04';
    'seven', 'hard', 7, '4.80e-07 1.10e-06', '4.80e-04 1.10e-03', '1.77e-06 1.3e-07', '4.16e-06 2.96e-06'};
  for i = 1:rows (table)
    [name, label, decibels] = table{i, 1:3};
    R = records (name);
    row = R(R(:, 1) == decibels, :);
    counts = counts_of (row, label);
    words = row(2);
    m = codes{find (strcmp (names, name))}.m;
    [event, bit, first] = bounds (spectra.(name), label, 1000 / (2 * (1000 + m)), decibels);
    [got, half] = interval (counts, words, 1000);
    where1 = sprintf ('%s %s %d dB', name, label, decibels);
    show ([where1 ': events per message bit, bound'], ...
          sprintf ('%.2e %.2e', counts(4) / words / 1000, event), table{i, 4});
    show ([where1 ': wrong messages, bound'], sprintf ('%.2e %.2e', counts(1) / words, 1000 * event), ...
          table{i, 5});
    show ([where1 ': bit error rate, half interval'], sprintf ('%.2e %.1e', got, half), table{i, 6});
    show ([where1 ': bit bound, free-distance term'], sprintf ('%.2e %.2e', bit, first), table{i, 7});
  end
  stated = {'5.5 2.9', '2.3 1.2'};
  at = [5 7];
  for i = 1:2
    rate = 1000 / 2012;
    p = q_function (sqrt (2 * rate * snr (at(i))));
    full = bounds (spectra.seven, 'hard', rate, at(i));
    w = 2:2:top;
    ties = sum (spectra.seven(1, w+1) .* exp (gammaln (w + 1) - 2 * gammaln (w / 2 + 1)) .* (p * (1 - p)) .^ (w / 2));
    R = records ('seven');
    row = R(R(:, 1) == at(i), :);
    got = counts_of (row, 'hard')(4) / row(2) / 1000;
    show (sprintf ('seven hard %d dB: event bound over simulation, with full and with half ties', at(i)), ...
          sprintf ('%.1f %.1f', full / got, (full - ties / 2) / got), stated{i});
  end
  stated = {'5.74 3.74 1.99', '4.75 2.63 2.12'};
  low = {'0.198 0.093 0.130 0.042', '0.370 0.154 0.251 0.041'};
  labels = {'hard', 'soft'};
  for i = 1:2
    R = records (names{i});
    rates = zeros (rows (R), 2);
    at = [0 0];
    for j = 1:2
      for r = 1:rows (R)
        rates(r, j) = interval (counts_of (R(r, :), labels{j}), R(r, 2), 1000);
      end
      at(j) = crossing ([R(:, 1), rates(:, j)], 1e-3);
    end
    show (sprintf ('%s: decibels for a bit error rate of 1e-3, hard and soft, and the gain', names{i}), ...
          sprintf ('%.2f %.2f %.2f', at(1), at(2), at(1) - at(2)), stated{i});
    show (sprintf ('%s: simulated bit error rates at 0 and 1 dB, hard and soft', names{i}), ...
          sprintf ('%.3f %.3f %.3f %.3f', rates(1, 1), rates(1, 2), rates(2, 1), rates(2, 2)), low{i});
  end
end

function main ()
  small = code (5, 7, 2);
  seven = code (base2dec ('171', 8), base2dec ('133', 8), 6);
  book = encode (messages (4), small);
  by_hand (small, book);
  brute_force (small, seven, book);
  cost (small, seven);
  small_channel (small, book);
  performance (small, seven);
  printf ('All chapter 83 numbers reproduced.\n');
end

main ();
