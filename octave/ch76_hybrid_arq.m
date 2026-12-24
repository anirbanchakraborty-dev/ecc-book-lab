% Recompute the numbers of chapter 76 of Error Correction Coding, "Hybrid ARQ".
%
%     octave --no-gui --quiet octave/ch76_hybrid_arq.m
%
% The twin of python/ch76_hybrid_arq.py. It prints the same lines and stops with
% exit code 1 at the first number that differs from the text. The simulated counts
% are read from data/ch76/simulation.txt.

1;

function show (label, value, stated)
  if islogical (value)
    if value
      value = 'True';
    else
      value = 'False';
    end
  elseif isnumeric (value)
    value = sprintf ('%d', value);
  end
  if strcmp (value, stated)
    printf ('%s: %s (chapter: %s) ok\n', label, value, stated);
  else
    printf ('%s: %s (chapter: %s) DIFFERS\n', label, value, stated);
    exit (1);
  end
end

function head (title)
  printf ('== %s\n', title);
end

function s = fix_ (x, digits)
  s = sprintf ('%.*f', digits, x);
end

function s = sci (x)
  s = regexprep (sprintf ('%.2e', x), 'e([+-])0*', 'e$1');
  s = strrep (s, 'e+', 'e');
end

function s = percent (x)
  if x < 0.01
    s = sprintf ('%.3f', 100 * x);
  else
    s = sprintf ('%.2f', 100 * x);
  end
end

function s = bits (word)
  s = char (word + 48);
end

function W = words ()
  % One word in each row, in the order of the messages 0000 to 1111.
  columns = ['1000'; '0100'; '0010'; '0001'; '1011'; '1101'; '0111'; '1110'; '1100'; '0110'; '0011'; '1001'] - '0';
  M = dec2bin (0:15, 4) - '0';
  W = mod (M * columns', 2);
end

function s = spectrum (W, places)
  w = sum (W(:, places), 2);
  parts = {};
  for k = unique (w)'
    parts{end + 1} = sprintf ('%d:%d', k, sum (w == k));
  end
  s = strjoin (parts, ' ');
end

function d = least (W, places)
  w = sum (W(:, places), 2);
  d = min (w(2:16));
end

function s = ranking (W, places, values)
  score = (1 - 2 * W(:, places)) * values';
  [~, order] = sort (score, 'descend');
  s = sprintf ('%s:%.1f %s:%.1f', dec2bin (order(1) - 1, 4), score(order(1)), dec2bin (order(2) - 1, 4), score(order(2)));
end

function v = crossing (f, low, high)
  sign_ = f (low) > 0;
  for k = 1:100
    middle = (low + high) / 2;
    if (f (middle) > 0) == sign_
      low = middle;
    else
      high = middle;
    end
  end
  v = (low + high) / 2;
end

% Each use of a short code gives [clean, alarm, slip].

function r = parity (p)
  clean = (1 - p) ^ 8;
  alarm = (1 - (1 - 2 * p) ^ 8) / 2;
  r = [clean, alarm, (1 - clean - alarm)];
end

function r = detect (p)
  q = 1 - p;
  clean = q ^ 8;
  slip = 14 * p ^ 4 * q ^ 4 + p ^ 8;
  r = [clean, (1 - clean - slip), slip];
end

function r = type_one (p)
  q = 1 - p;
  clean = q ^ 8 + 8 * p * q ^ 7;
  alarm = 28 * p ^ 2 * q ^ 6 + 56 * p ^ 4 * q ^ 4 + 28 * p ^ 6 * q ^ 2;
  slip = 56 * p ^ 3 * q ^ 5 + 14 * p ^ 4 * q ^ 4 + 56 * p ^ 5 * q ^ 3 + 8 * p ^ 7 * q + p ^ 8;
  r = [clean, alarm, slip];
end

function r = correct_ (p)
  q = 1 - p;
  clean = q ^ 7 + 7 * p * q ^ 6;
  r = [clean, 0, (1 - clean)];
end

function g = goodput (rate, use, p)
  g = rate * use (p)(1);
end

function v = residual (use, p)
  r = use (p);
  v = r(3) / (1 - r(2));
end

function v = information (snr)
  s = sqrt (1 / snr);
  steps = 2000;
  h = 20 * s / steps;
  y = 1 - 10 * s + (0:steps) * h;
  z = -2 * y * snr;
  loss = z / log (2);
  small = z < 700;
  loss(small) = log2 (1 + exp (z(small)));
  weight = 2 * ones (1, steps + 1);
  weight(2:2:end) = 4;
  weight([1, end]) = 1;
  v = 1 - sum (weight .* exp (-(y - 1) .^ 2 * snr / 2) / (s * sqrt (2 * pi)) .* loss) * h / 3;
end

function r = ratio (db)
  r = 10 ^ (db / 10);
end

function t = tail_ (x)
  t = erfc (x / sqrt (2)) / 2;
end

function v = union_ (W, places, snr)
  w = sum (W(:, places), 2);
  v = 0;
  for k = unique (w(w > 0))'
    v = v + sum (w == k) * tail_ (sqrt (k * snr));
  end
end

function v = level (target, factor)
  v = 10 * log10 (crossing (@(g) information (factor * g) - target, 0.01, 10));
end

function rows = read_record ()
  here = fileparts (mfilename ('fullpath'));
  lines = strsplit (strtrim (fileread (fullfile (here, '..', 'data', 'ch76', 'simulation.txt'))), "\n");
  rows = [];
  for k = 1:numel (lines)
    if strncmp (lines{k}, 'rounds ', 7)
      rows(end + 1, :) = sscanf (lines{k}(8:end), '%d')';
    end
  end
end

function by_hand (W)
  head ('eight bits that cannot be repaired, and four more');
  word = W(12, :);
  show ('the word of 1011', bits (word), '101110001100');
  received = word(1:8);
  received([2, 5]) = 1 - received([2, 5]);
  show ('received, bits 2 and 5 wrong', bits (received), '11110000');
  d = sum (W(:, 1:8) ~= received, 2);
  show ('nearest distance in eight bits', min (d), '2');
  near = find (d == 2);
  names = {};
  ends = {};
  for i = near'
    names{end + 1} = dec2bin (i - 1, 4);
    ends{end + 1} = bits (W(i, 9:12));
  end
  show ('messages at that distance', strjoin (names, ' '), '0111 1011 1101 1110');
  show ('their last four bits', strjoin (ends, ' '), '1001 1100 0110 0011');
  long = sum (W ~= [received, word(9:12)], 2);
  show ('their distances in twelve bits', strtrim (sprintf ('%d ', long(near))), '4 2 4 6');
  long = sort (long);
  show ('nearest and next of all sixteen', sprintf ('%d %d', long(1), long(2)), '2 4');
end

function family (W)
  head ('the nested family');
  stated = {'1 0:1 1:4 2:6 3:4 4:1', '1 0:1 1:1 2:6 3:6 4:1 5:1', '2 0:1 2:3 3:8 4:3 6:1', ...
            '3 0:1 3:7 4:7 7:1', '4 0:1 4:14 8:1', '4 0:1 4:6 5:8 8:1', '4 0:1 4:2 5:8 6:4 8:1', ...
            '5 0:1 5:6 6:6 7:2 8:1', '6 0:1 6:12 8:3'};
  for n = 4:12
    show (sprintf ('%d bits, distance and weights', n), sprintf ('%d %s', least (W, 1:n), spectrum (W, 1:n)), stated{n - 3});
  end
  show ('bits 7 to 12 alone', sprintf ('%d %s', least (W, 7:12), spectrum (W, 7:12)), '2 0:1 2:4 3:6 4:3 5:2');
  twice = [1:6, 1:6];
  show ('bits 1 to 6 twice', sprintf ('%d %s', least (W, twice), spectrum (W, twice)), '4 0:1 4:3 6:8 8:3 12:1');
  show ('bits 9 to 12 alone, distance', least (W, 9:12), '0');
  empty = find (~any (W(:, 9:12), 2));
  show ('messages with zeros in bits 9 to 12', sprintf ('%s %s', dec2bin (empty(1) - 1, 4), dec2bin (empty(2) - 1, 4)), '0000 1111');
  show ('bits 5 to 8 alone, distance', least (W, 5:8), '1');
  back = mod ([sum(W(:, [5, 6, 8]), 2), sum(W(:, [6, 7, 8]), 2), sum(W(:, [5, 7, 8]), 2), sum(W(:, [5, 6, 7]), 2)], 2);
  show ('the message from bits 5 to 8', isequal (back, W(:, 1:4)), 'True');
  show ('bits 1 to 4 with bits 9 and 10', least (W, [1, 2, 3, 4, 9, 10]), '1');
  stated = {'1', '2', '3'};
  for n = 5:7
    most = 0;
    for chosen = nchoosek (1:8, n)'
      most = max (most, least (W, chosen'));
    end
    show (sprintf ('greatest distance of %d bits out of the first eight', n), most, stated{n - 4});
  end
  show ('bits 1 to 8 twice', least (W, [1:8, 1:8]), '8');
end

function short_code (W)
  head ('one short code, four uses');
  E = dec2bin (0:255, 8) - '0';
  weight = sum (E, 2);
  d = zeros (256, 1);
  for i = 1:256
    d(i) = min (sum (W(:, 1:8) ~= E(i, :), 2));
  end
  kinds = {'clean', 'alarm', 'slip'};
  masks = {(d < 2 & weight <= 1), (d == 2), (d < 2 & weight > 1)};
  stated = {'0:1 1:8', '2:28 4:56 6:28', '3:56 4:14 5:56 7:8 8:1'};
  for k = 1:3
    w = weight(masks{k});
    parts = {};
    for v = unique (w)'
      parts{end + 1} = sprintf ('%d:%d', v, sum (w == v));
    end
    show ([kinds{k}, ' patterns by weight'], strjoin (parts, ' '), stated{k});
  end
  one = type_one (0.01);
  show ('p = 0.01, type I clean', fix_ (one(1), 6), '0.997310');
  show ('p = 0.01, type I alarm', sci (one(2)), '2.64e-3');
  show ('p = 0.01, type I slip', sci (one(3)), '5.34e-5');
  show ('p = 0.01, words sent per word accepted', fix_ (1 / (1 - one(2)), 5), '1.00264');
  show ('p = 0.01, type I accepted throughput', fix_ ((1 - one(2)) / 2, 4), '0.4987');
  show ('p = 0.01, eight bits all right', fix_ (0.99 ^ 8, 4), '0.9227');
  show ('p = 0.01, detection alone, throughput', fix_ (goodput (1 / 2, @detect, 0.01), 4), '0.4614');
  show ('p = 0.01, detection alone, share wrong', sci (residual (@detect, 0.01)), '1.46e-7');
  names = {'parity ARQ', 'type I', 'correction alone'};
  rates = [7 / 8, 1 / 2, 4 / 7];
  uses = {@parity, @type_one, @correct_};
  points = [0.001, 0.01, 0.05, 0.1];
  stated = {'0.8680 2.81e-5 0.5000 5.57e-8 0.5714 2.09e-5', '0.8074 2.85e-3 0.4987 5.35e-5 0.5703 2.03e-3', ...
            '0.5805 7.24e-2 0.4714 5.80e-3 0.5461 4.44e-2', '0.3767 2.63e-1 0.4066 4.06e-2 0.4859 1.50e-1'};
  for i = 1:4
    p = points(i);
    parts = {};
    for k = 1:3
      parts{end + 1} = sprintf ('%.4f %s', goodput (rates(k), uses{k}, p), sci (residual (uses{k}, p)));
    end
    show (sprintf ('p = %g, throughput and share wrong', p), strjoin (parts, ' '), stated{i});
  end
  show ('wrong share, correction alone over type I, p = 0.01', ...
        fix_ (residual (@correct_, 0.01) / residual (@type_one, 0.01), 0), '38');
  first = crossing (@(p) goodput (7 / 8, @parity, p) - goodput (4 / 7, @correct_, p), 1e-4, 0.3);
  show ('parity ARQ meets correction alone', fix_ (first, 4), '0.0592');
  show ('the same from the quadratic', fix_ ((290 - sqrt (290 ^ 2 - 4 * 49 * 17)) / 98, 4), '0.0592');
  second = crossing (@(p) goodput (7 / 8, @parity, p) - goodput (1 / 2, @type_one, p), 1e-4, 0.3);
  show ('parity ARQ meets type I', fix_ (second, 4), '0.0857');
  show ('three thirty-fifths', fix_ (3 / 35, 4), '0.0857');
  limits = {'0.0059', '0.0271', '0.0070'};
  there = {'0.8343', '0.4908', '0.5709'};
  p = zeros (1, 3);
  for k = 1:3
    p(k) = crossing (@(v) residual (uses{k}, v) - 1e-3, 1e-5, 0.2);
    show ([names{k}, ', p where one accepted word in 1000 is wrong'], fix_ (p(k), 4), limits{k});
  end
  for k = 1:3
    show ([names{k}, ', throughput there'], fix_ (goodput (rates(k), uses{k}, p(k)), 4), there{k});
  end
end

function two_copies (W, one, two)
  head ('two copies added');
  total = one + two;
  show ('bits 1 to 6 of the word', bits (W(12, 1:6)), '101110');
  show ('signs of the first copy', bits (one < 0), '111010');
  show ('signs of the second copy', bits (two < 0), '100100');
  show ('the sums', strtrim (sprintf ('%.1f ', total)), '-2.9 -0.1 -0.4 -0.3 -0.8 3.1');
  show ('signs of the sums', bits (total < 0), '111110');
  show ('first copy, two best', ranking (W, 1:6, one), '1100:4.7 1110:4.1');
  show ('first copy, 1011', fix_ ((1 - 2 * W(12, 1:6)) * one', 1), '3.5');
  show ('second copy, two best', ranking (W, 1:6, two), '1001:4.5 1011:3.9');
  show ('sums, two best', ranking (W, 1:6, total), '1011:7.4 1100:6.2');
  show ('SNR of copies with noise variances 1 and 4, weighted', fix_ (1 + 1 / 4, 2), '1.25');
  show ('the same, added without weights', fix_ (4 / 5, 2), '0.80');
  show ('weighted gain over the first copy in dB', fix_ (10 * log10 (1.25), 2), '0.97');
  show ('two equal copies in dB', fix_ (10 * log10 (2), 2), '3.01');
  show ('three equal copies in dB', fix_ (10 * log10 (3), 2), '4.77');
end

function new_bits (W, one, fresh)
  head ('six new bits');
  show ('bits 7 to 12 of the word', bits (W(12, 7:12)), '001100');
  show ('signs of the new values', bits (fresh < 0), '111100');
  show ('new values alone, two best', ranking (W, 7:12, fresh), '0100:4.4 1011:3.8');
  show ('all twelve values, two best', ranking (W, 1:12, [one, fresh]), '1011:7.3 1100:3.9');
end

function accumulate ()
  head ('mutual information');
  points = [-10, -6, -3, 0, 3, 6];
  stated = {'0.0687 0.1375 0.1314 1.05', '0.1614 0.3229 0.2916 1.11', '0.2910 0.5821 0.4867 1.20', ...
            '0.4859 0.9719 0.7215 1.35', '0.7207 1.4413 0.9124 1.58', '0.9119 1.8238 0.9903 1.84'};
  for i = 1:6
    one = information (ratio (points(i)));
    two = information (2 * ratio (points(i)));
    show (sprintf ('%d dB, one value, two new bits, one bit twice, their ratio', points(i)), ...
          sprintf ('%.4f %.4f %.4f %.2f', one, 2 * one, two, 2 * one / two), stated{i});
  end
end

function thresholds ()
  head ('thresholds of long codes with 4 message bits for each 6 sent at first');
  show ('first piece alone', fix_ (level (2 / 3, 1), 2), '2.31');
  show ('two pieces of new bits', fix_ (level (1 / 3, 1), 2), '-2.26');
  show ('one piece twice', fix_ (level (2 / 3, 2), 2), '-0.70');
  show ('difference', fix_ (level (2 / 3, 2) - level (1 / 3, 1), 2), '1.55');
end

function s = percents (v)
  parts = {};
  for x = v
    parts{end + 1} = percent (x);
  end
  s = strjoin (parts, ' ');
end

function simulated (W)
  head ('the simulation, from the record');
  wrong = {'45.18 45.86 21.90 17.45', '29.69 30.58 9.14 6.05', '14.98 15.76 2.21 1.02', '4.94 5.44 0.276 0.053'};
  spread = {'0.154 0.154 0.128 0.118', '0.142 0.143 0.089 0.074', '0.111 0.113 0.046 0.031', '0.067 0.070 0.016 0.007'};
  bounds = {'126.15 127.31 41.49 34.71', '64.44 65.80 13.28 9.29', '24.81 26.03 2.64 1.28', '6.40 7.08 0.271 0.063'};
  both = {'17.54 14.55 0.3787 0.3924', '6.90 4.84 0.4786 0.4892', '1.55 0.792 0.5708 0.5752', '0.170 0.039 0.6342 0.6351'};
  once = {'0.3655', '0.4687', '0.5668', '0.6338'};
  places = {1:6, 7:12, [1:6, 1:6], 1:12};
  record = read_record ();
  margins = [];
  for i = 1:rows (record)
    db = record(i, 1);
    shares = record(i, 3:8) / record(i, 2);
    half = 1.96 * sqrt (shares .* (1 - shares) / record(i, 2));
    show (sprintf ('%d dB, percent wrong', db), percents (shares(1:4)), wrong{i});
    show (sprintf ('%d dB, 95 percent margins', db), strtrim (sprintf ('%.3f ', 100 * half(1:4))), spread{i});
    u = zeros (1, 4);
    for k = 1:4
      u(k) = union_ (W, places{k}, ratio (db));
    end
    show (sprintf ('%d dB, union bounds in percent', db), percents (u), bounds{i});
    rate = 2 / 3 * (1 - shares(5:6)) / (1 + shares(1));
    show (sprintf ('%d dB, wrong after two rounds in percent, throughput', db), ...
          sprintf ('%s %.4f %.4f', percents (shares(5:6)), rate(1), rate(2)), both{i});
    show (sprintf ('%d dB, throughput without a second round', db), fix_ (2 / 3 * (1 - shares(1)), 4), once{i});
    margins = [margins, ((2 / 3 * half(5:6) + rate * half(1)) / (1 + shares(1)))];
    show (sprintf ('%d dB, bits 7 to 12 are worse than bits 1 to 6 by more than both margins', db), ...
          shares(2) - shares(1) > half(1) + half(2), 'True');
  end
  show ('every throughput margin is below 0.001', max (margins) < 0.001, 'True');
end

function buffer ()
  head ('the circular buffer of base graph 1, lifting size 384');
  size_ = 66 * 384;
  show ('length', size_, '25344');
  starts = [0, floor([17, 33, 56] * size_ / (66 * 384)) * 384];
  show ('starts', strtrim (sprintf ('%d ', starts)), '0 6528 12672 21504');
  show ('message positions kept', 20 * 384, '7680');
  show ('message bits', 22 * 384, '8448');
  show ('last position of 12000 bits from start 56', mod (21504 + 12000 - 1, size_), '8159');
  show ('bits before the wrap', size_ - 21504, '3840');
  second = mod (6528 + (0:11999), size_);
  show ('positions shared by two transmissions of 12000 bits, versions 0 and 1', sum (second < 12000), '5472');
  third = mod (12672 + (0:11999), size_);
  show ('the same for versions 0 and 2', sum (third < 12000), '0');
end

function main ()
  W = words ();
  one = [-1.6, -0.6, -0.6, 0.6, -0.9, 1.6];
  two = [-1.3, 0.5, 0.2, -0.9, 0.1, 1.5];
  fresh = [-0.1, -0.2, -0.4, -0.8, 0.9, 2.0];
  by_hand (W);
  family (W);
  short_code (W);
  two_copies (W, one, two);
  new_bits (W, one, fresh);
  accumulate ();
  thresholds ();
  simulated (W);
  buffer ();
  disp ('All chapter 76 numbers reproduced.');
end

main ();
