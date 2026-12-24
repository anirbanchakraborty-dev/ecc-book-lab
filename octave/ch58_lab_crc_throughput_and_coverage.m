% Reproduce every number in chapter 58 of Error Correction Coding,
% "Lab: CRC Throughput and Coverage", in GNU Octave.
%
% Run it from the repository root:
%
%     octave --no-window-system --norc --quiet octave/ch58_lab_crc_throughput_and_coverage.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge
% packages. It is the Octave twin of python/ch58_lab_crc_throughput_and_coverage.py
% and prints the same lines, which tools/compare-routes.sh checks.
%
% The gate counts are read from data/ch58/sweep.json and the counted frames from
% data/ch58/coverage.json with jsondecode. The rest is computed here with
% matrices of zeros and ones: the powers of x modulo g(x) are the columns of one
% matrix, and the weights of the dual code are the row sums of a product modulo 2,
% taken a block at a time because CRC-16 has 65,536 dual words of 4,112 bits.

1;

function same (label, c, s)
  if (isnumeric (c) || islogical (c))
    c = sprintf ('%d', c);
  end
  if (isnumeric (s))
    s = sprintf ('%d', s);
  end
  printf ('  %-62s %-18s %s\n', label, c, s);
  if (! strcmp (c, s))
    printf ("MISMATCH in '%s': computed %s, the chapter states %s\n", label, c, s);
    exit (1);
  end
end

function section (name)
  printf ('\n%s\n', name);
end

function s = truth (x)
  if (x)
    s = 'True';
  else
    s = 'False';
  end
end

function M = powers (r, poly, first, count)
  % Column k holds x^(first + k - 1) modulo g(x), the coefficient of x^i in row i + 1.
  g = bitget (poly, 1:r)';
  v = zeros (r, 1);
  v(1) = 1;
  M = zeros (r, count);
  for k = 0:(first + count - 1)
    if (k >= first)
      M(:, k - first + 1) = v;
    end
    top = v(r);
    v = [0; v(1:r-1)];
    if (top)
      v = mod (v + g, 2);
    end
  end
end

function n = ones_in (r, poly, w)
  n = sum (powers (r, poly, r, w)(:));
end

function n = largest (r, poly, w)
  n = max (sum ([powers(r, poly, r, w), powers(r, poly, w, r)], 2));
end

function n = ceil_log2 (m)
  n = 0;
  while (2 ^ n < m)
    n = n + 1;
  end
end

function n = beats (bytes, w)
  n = ceil (8 * bytes / w);
end

function d = dual_weights (r, poly, n)
  % d.w and d.b: each weight in the dual code, and how many of its words have it.
  H = powers (r, poly, 0, n);
  total = 2 ^ r;
  count = zeros (1, n + 1);
  for start = 0:2048:(total - 1)
    t = (start:min (start + 2047, total - 1))';
    U = zeros (numel (t), r);
    for i = 1:r
      U(:, i) = bitget (t, i);
    end
    w = sum (mod (U * H, 2), 2);
    count = count + accumarray (w + 1, 1, [n + 1, 1])';
  end
  d.w = find (count) - 1;
  d.b = count(d.w + 1);
  d.r = r;
  d.n = n;
end

function c = choose (n, k)
  if (k < 0 || k > n)
    c = 0;
  else
    c = 1;
    for i = 1:k
      c = c * (n - k + i) / i;
    end
  end
end

function a = weight (d, i)
  % A_i from the MacWilliams identity. Every product stays below 2^53.
  a = 0;
  for k = 1:numel (d.w)
    j = d.w(k);
    inner = 0;
    for s = 0:i
      inner = inner + (-1) ^ s * choose (j, s) * choose (d.n - j, i - s);
    end
    a = a + d.b(k) * inner;
  end
  a = a / 2 ^ d.r;
end

function v = missed (d, p)
  v = sum (d.b .* (1 - 2 * p) .^ d.w) / 2 ^ d.r - (1 - p) ^ d.n;
end

function [low, high] = wilson (m, n)
  z = 1.96;
  share = m / n;
  center = share + z * z / (2 * n);
  half = z * sqrt (share * (1 - share) / n + z * z / (4 * n * n));
  low = max (0, (center - half) / (1 + z * z / n));
  high = (center + half) / (1 + z * z / n);
end

function s = cells (part, crc, form, flow, name, widths)
  s = {};
  for w = widths
    v = part(sprintf ('%s %s %d %s %s', crc, form, w, name, flow));
    s{end + 1} = sprintf ('%d/%d', v(1), v(2));
  end
end

function v = step_of (part, crc, form, w, name, flow)
  v = part(sprintf ('%s %s %d %s %s', crc, form, w, name, flow));
end

function s = joined (format, v)
  s = strtrim (sprintf ([format ' '], v));
end

function main ()
  data = fullfile (fileparts (fileparts (mfilename ('fullpath'))), 'data', 'ch58');
  widths = [8 16 32 64 128 256 512];
  crcs = {'crc8_smbus', 8, hex2dec('07'); 'crc16_t10dif', 16, hex2dec('8BB7'); ...
          'crc32', 32, hex2dec('04C11DB7'); 'crc32c', 32, hex2dec('1EDC6F41')};
  p32 = hex2dec ('04C11DB7');
  shared = {'21/3 44/5 79/6 154/7 297/8 425/9 682/10', '43/5 82/6 142/7 238/8 444/9 822/10 1514/12', ...
            '71/5 125/6 254/6 452/7 839/9 1555/9 2895/10', '81/5 145/6 252/7 454/7 845/9 1556/10 2882/11'};
  rows = {'generator', '114/4 215/5 452/6 937/6 1995/7 3976/8 7989/9'; ...
          'written', '91/4 162/5 332/6 684/6 1401/7 2790/8 5556/9'; ...
          'area', '84/4 150/5 322/6 669/6 1369/7 2724/8 5444/9'; ...
          'delay', '93/4 164/5 326/6 674/6 1391/7 2747/8 5459/9'};
  stated_flops = {'17 27 38 50 63 77 92', '33 51 70 90 111 133 156', '65 99 134 170 207 245 284'};
  campaign = { ...
    'usb5 3', '24 181059 1.807e+05 1.077e-02 1.07e-02 1.08e-02'; ...
    'usb5 5', '24 7180 7146 4.259e-04 4.18e-04 4.38e-04'; ...
    'usb5 7', '26 595 563 8.389e-06 8.18e-06 9.61e-06'; ...
    'usb5 10', '26 0 1.176 1.753e-08 0.00e+00 5.72e-08'; ...
    'parity5 3', '24 158142 1.583e+05 9.438e-03 9.38e-03 9.47e-03'; ...
    'parity5 5', '24 12050 1.196e+04 7.131e-04 7.06e-04 7.31e-04'; ...
    'parity5 7', '26 3738 3700 5.514e-05 5.39e-05 5.75e-05'; ...
    'parity5 10', '26 55 63.14 9.408e-07 6.30e-07 1.07e-06'; ...
    'crc8_07 1', '24 65362 6.554e+04 3.906e-03 3.87e-03 3.93e-03'; ...
    'crc8_07 3', '24 65042 6.515e+04 3.883e-03 3.85e-03 3.91e-03'; ...
    'crc8_07 5', '24 17789 1.773e+04 1.057e-03 1.04e-03 1.08e-03'; ...
    'crc8_07 6', '26 11631 1.17e+04 1.744e-04 1.70e-04 1.76e-04'; ...
    'crc8_07 7', '26 1183 1217 1.814e-05 1.67e-05 1.87e-05'; ...
    'crc8_07 8', '28 365 394.8 1.471e-06 1.23e-06 1.51e-06'; ...
    'crc8_07 10', '26 2 0.4698 7.000e-09 8.17e-09 1.09e-07'; ...
    'crc8_1d 1', '24 65867 6.554e+04 3.906e-03 3.90e-03 3.96e-03'; ...
    'crc8_1d 3', '24 65728 6.534e+04 3.895e-03 3.89e-03 3.95e-03'; ...
    'crc8_1d 5', '24 28017 2.793e+04 1.665e-03 1.65e-03 1.69e-03'; ...
    'crc8_1d 6', '26 30376 3.056e+04 4.554e-04 4.48e-04 4.58e-04'; ...
    'crc8_1d 7', '26 5746 5758 8.580e-05 8.34e-05 8.79e-05'; ...
    'crc8_1d 8', '28 3574 3548 1.322e-05 1.29e-05 1.38e-05'; ...
    'crc8_1d 10', '26 17 16.24 2.420e-07 1.58e-07 4.06e-07'; ...
    'crc8_07_long 5', '24 49191 4.967e+04 2.960e-03 2.91e-03 2.96e-03'; ...
    'crc8_07_long 7', '24 5734 5715 3.407e-04 3.33e-04 3.51e-04'; ...
    'crc8_07_long 8', '26 6482 6475 9.648e-05 9.43e-05 9.90e-05'; ...
    'crc8_07_long 10', '26 498 511.1 7.617e-06 6.80e-06 8.10e-06'; ...
    'crc16_t10dif 8', '24 270 256 1.526e-05 1.43e-05 1.81e-05'; ...
    'crc16_t10dif 12', '24 30 21.58 1.286e-06 1.25e-06 2.55e-06'; ...
    'crc32 7', '24 0 0.003906 2.328e-10 0.00e+00 2.29e-07'};

  record = jsondecode (fileread (fullfile (data, 'sweep.json'))).runs;
  part = containers.Map ();
  flops = containers.Map ();
  netlists = 0;
  compared = 0;
  for k = 1:numel (record)
    if (iscell (record))
      row = record{k};
    else
      row = record(k);
    end
    compared = compared + row.crcs_compared;
    flops(sprintf ('%s %s %d', row.crc, row.form, row.bits)) = row.flops;
    names = fieldnames (row.parts);
    for a = 1:numel (names)
      counts = row.parts.(names{a});
      if (isempty (counts))
        continue;
      end
      netlists = netlists + 3;
      flows = fieldnames (counts);
      for b = 1:numel (flows)
        c = counts.(flows{b});
        part(sprintf ('%s %s %d %s %s', row.crc, row.form, row.bits, names{a}, flows{b})) = [c.gates, c.levels];
      end
    end
  end

  printf ('Chapter 58: Lab: CRC Throughput and Coverage\n');
  section ('What was synthesized and checked');
  same ('modules', numel (record), 61);
  same ('netlists of parts', netlists, 270);
  same ('CRCs compared at the outputs of whole modules', compared, 199355);

  section ('Gates and levels, pairs shared, as the generator counts them');
  for k = 1:4
    got = cells (part, crcs{k, 1}, 'shared', 'generator', 'step', widths);
    want = strsplit (shared{k}, ' ');
    for j = 1:7
      same (sprintf ('%s, %d bits', crcs{k, 1}, widths(j)), got{j}, want{j});
    end
  end
  section ('CRC-32, rows alone, after each flow');
  for k = 1:4
    got = cells (part, 'crc32', 'rows', rows{k, 1}, 'step', widths);
    want = strsplit (rows{k, 2}, ' ');
    for j = 1:7
      same (sprintf ('%s, %d bits', rows{k, 1}, widths(j)), got{j}, want{j});
    end
  end
  section ('Flip-flops');
  for k = 1:3
    v = arrayfun (@(w) flops(sprintf ('%s shared %d', crcs{k, 1}, w)), widths);
    same (crcs{k, 1}, joined ('%d', v), stated_flops{k});
  end
  same ('formula at r = 32, W = 512', (6 + 2) * 32 + (6 + 1) + 6 * 7 / 2, 284);

  section ('What the counts say');
  G = zeros (7, 2);
  A = zeros (7, 2);
  for j = 1:7
    G(j, :) = step_of (part, 'crc32', 'shared', widths(j), 'step', 'generator');
    A(j, :) = step_of (part, 'crc32', 'rows', widths(j), 'step', 'generator');
  end
  g = G(:, 1)';
  levels = G(:, 2)';
  a = A(:, 1)';
  same ('shared gates, 512 over 64', sprintf ('%.2f', g(7) / g(4)), '6.40');
  same ('rows alone, 512 over 64', sprintf ('%.2f', a(7) / a(4)), '8.53');
  same ('shared gates a bit at 8', sprintf ('%.2f', g(1) / 8), '8.88');
  same ('shared gates a bit at 512', sprintf ('%.2f', g(7) / 512), '5.65');
  same ('rows alone, gates a bit at 8', sprintf ('%.2f', a(1) / 8), '14.25');
  same ('rows alone, gates a bit at 512', sprintf ('%.2f', a(7) / 512), '15.60');
  same ('saved by sharing at 8, percent', sprintf ('%.1f', 100 * (1 - g(1) / a(1))), '37.7');
  same ('saved by sharing at 512, percent', sprintf ('%.1f', 100 * (1 - g(7) / a(7))), '63.8');
  area = step_of (part, 'crc32', 'rows', 512, 'step', 'area')(1);
  same ("ABC's rows over the shared form at 512", sprintf ('%.2f', area / g(7)), '1.88');
  small = step_of (part, 'crc8_smbus', 'shared', 512, 'step', 'generator')(1);
  same ('CRC-32 over CRC-8 at 512, shared', sprintf ('%.2f', g(7) / small), '4.24');
  trims = zeros (1, 6);
  for k = 0:5
    trims(k + 1) = step_of (part, 'crc32', 'shared', 512, sprintf ('trim%d', 8 * 2 ^ k), 'generator')(1);
  end
  same ('gates of the six trims of CRC-32', joined ('%d', trims), '61 121 210 224 218 214');
  same ('all six together', sum (trims), 1048);
  same ('step and trims at 512', sum (trims) + g(7), 3943);

  section ('Ones in the matrices, against the gates of the rows');
  for k = 1:4
    equal = true;
    for w = widths
      equal = equal && ones_in (crcs{k, 2}, crcs{k, 3}, w) == step_of (part, crcs{k, 1}, 'rows', w, 'step', 'generator')(1);
    end
    same (sprintf ('%s, equal at every width', crcs{k, 1}), truth (equal), 'True');
  end
  same ('CRC-32 at 512, ones', ones_in (32, p32, 512), 7989);
  same ('half of 32 x 512', 32 * 512 / 2, 8192);
  same ('CRC-8 at 8, ones', ones_in (8, 7, 8), 26);
  same ('CRC-8 at 8, weights of the columns', joined ('%d', sum (powers (8, 7, 8, 8), 1)), '3 3 3 3 3 3 5 3');

  section ('Largest rows and the fewest levels they allow, CRC-32');
  most = arrayfun (@(w) largest (32, p32, w), widths);
  same ('inputs in the largest row', joined ('%d', most), '14 20 34 52 89 157 288');
  same ('fewest levels', joined ('%d', arrayfun (@ceil_log2, most)), '4 5 6 6 7 8 9');

  section ('CRC-32 with the data sums registered ahead');
  wide = widths(3:7);
  same ('data part', strjoin (cells (part, 'crc32', 'ahead', 'generator', 'data', wide), ' '), ...
        '222/5 420/7 807/8 1523/9 2863/10');
  same ('loop', strjoin (cells (part, 'crc32', 'ahead', 'generator', 'loop', wide), ' '), ...
        '254/5 249/5 260/6 243/6 255/6');
  same ('flip-flops', joined ('%d', arrayfun (@(w) flops(sprintf ('crc32 ahead %d', w)), wide)), '170 207 245 284 324');
  same ('bound on the loop, r = 32', ceil_log2 (33), 6);
  extra = step_of (part, 'crc32', 'ahead', 512, 'data', 'generator')(1) ...
          + step_of (part, 'crc32', 'ahead', 512, 'loop', 'generator')(1) - g(7);
  same ('gates added at 512', extra, 223);

  section ('The model of throughput, CRC-32');
  model = {0, '1.60 2.67 5.33 9.14 14.22 28.44 51.20', '5.60'; 5, '0.80 1.45 2.91 5.33 9.14 18.29 34.13', '6.40'; ...
           20, '0.32 0.62 1.23 2.37 4.41 8.83 17.07', '7.20'};
  for k = 1:3
    same (sprintf ('bits a level delay, overhead %d', model{k, 1}), ...
          joined ('%.2f', widths ./ (model{k, 1} + levels)), model{k, 2});
  end
  for k = 1:3
    same (sprintf ('gain from 64 to 512 bits, overhead %d', model{k, 1}), ...
          sprintf ('%.2f', 8 * (model{k, 1} + levels(4)) / (model{k, 1} + levels(7))), model{k, 3});
  end
  sizes = {64, 512, '1 512.0'; 65, 512, '2 260.0'; 1500, 512, '24 500.0'; 1500, 64, '188 63.8'; 65, 64, '9 57.8'; ...
           9000, 512, '141 510.6'};
  for k = 1:6
    n = beats (sizes{k, 1}, sizes{k, 2});
    same (sprintf ('%d bytes at %d bits, clocks and bits a clock', sizes{k, 1}, sizes{k, 2}), ...
          sprintf ('%d %.1f', n, 8 * sizes{k, 1} / n), sizes{k, 3});
  end

  section ('Exact weights');
  dual.usb5 = dual_weights (5, 5, 16);
  dual.parity5 = dual_weights (5, 11, 16);
  dual.crc8_07 = dual_weights (8, 7, 72);
  dual.crc8_1d = dual_weights (8, 29, 72);
  dual.crc8_07_long = dual_weights (8, 7, 136);
  dual.crc16_t10dif = dual_weights (16, hex2dec ('8BB7'), 4112);
  words = {'usb5', '0 19 60 137 257'; 'parity5', '1 0 133 0 469'; 'crc8_07', '0 0 8224 0 1219469'; ...
           'crc8_1d', '0 274 3997 53824 611205'; 'crc8_07_long', '9 0 108466 0 61354986'};
  for k = 1:5
    v = arrayfun (@(i) weight (dual.(words{k, 1}), i), 2:6);
    same (sprintf ('%s, words of weight 2 to 6', words{k, 1}), joined ('%d', v), words{k, 2});
  end
  same ('patterns of weight 3 and 4 in 72 bits', sprintf ('%d %d', choose (72, 3), choose (72, 4)), '59640 1028790');
  shares = {'crc8_1d', 3, '1.176'; 'crc8_07', 4, '2.046'; 'crc8_1d', 4, '0.995'; 'crc8_07', 6, '1.998'; ...
            'crc8_1d', 6, '1.001'};
  for k = 1:5
    i = shares{k, 2};
    same (sprintf ('%s, share of weight %d over 2^-8', shares{k, 1}, i), ...
          sprintf ('%.3f', 256 * weight (dual.(shares{k, 1}), i) / choose (72, i)), shares{k, 3});
  end
  p = 1 / 256;
  q = 1 / 1024;
  first = 8224 * p ^ 4 * (1 - p) ^ 68;
  exact = missed (dual.crc8_07, p);
  same ('0x07 at 2^-8, term of weight 4', sprintf ('%.4g', first), '1.467e-06');
  same ('0x07 at 2^-8, exact', sprintf ('%.4g', exact), '1.471e-06');
  same ('term of weight 4, percent of the whole', sprintf ('%.1f', 100 * first / exact), '99.8');
  damaged = 1 - (1 - p) ^ 72;
  same ('one damaged frame in 256 over the exact value', sprintf ('%.0f', p * damaged / exact), '652');
  same ('0x07, 128 over 64 message bits at 2^-10', ...
        sprintf ('%.0f', missed (dual.crc8_07_long, q) / missed (dual.crc8_07, q)), '1088');
  same ('the nine double errors, percent of it', ...
        sprintf ('%.1f', 100 * 9 * q ^ 2 * (1 - q) ^ 134 / missed (dual.crc8_07_long, q)), '98.9');
  same ('0x1D over 0x07 at 2^-8', sprintf ('%.2f', missed (dual.crc8_1d, p) / exact), '8.99');
  same ('0x1D over 0x07 at 2^-3', sprintf ('%.3f', missed (dual.crc8_1d, 1 / 8) / missed (dual.crc8_07, 1 / 8)), '1.003');
  same ('0x0B over 0x05 at 2^-10', sprintf ('%.1f', missed (dual.parity5, q) / missed (dual.usb5, q)), '53.7');
  same ('0x0B over 0x05 at 2^-3', sprintf ('%.3f', missed (dual.parity5, 1 / 8) / missed (dual.usb5, 1 / 8)), '0.876');
  names = fieldnames (dual);
  below = true;
  for k = 1:numel (names)
    for m = 1:13
      below = below && missed (dual.(names{k}), 2 ^ -m) * 2 ^ dual.(names{k}).r <= 1;
    end
  end
  same ('no code above 2^-r at the rates 2^-1 to 2^-13', truth (below), 'True');

  section ('The campaign: frames, undetected, expected, exact rate, interval');
  runs = jsondecode (fileread (fullfile (data, 'coverage.json'))).runs;
  same ('runs', numel (runs), size (campaign, 1));
  same ('frames sent', sum ([runs.frames]), 1593835520);
  inside = 0;
  for k = 1:numel (runs)
    x = runs(k);
    if (isfield (dual, x.code))
      rate = missed (dual.(x.code), 2 ^ -x.m);
    else
      rate = 2 ^ -32;
    end
    [low, high] = wilson (x.undetected, x.frames);
    inside = inside + (low <= rate && rate <= high);
    j = find (strcmp (campaign(:, 1), sprintf ('%s %d', x.code, x.m)));
    same (sprintf ('%s at 2^-%d', x.code, x.m), ...
          sprintf ('%d %d %.4g %.3e %.2e %.2e', log2 (x.frames), x.undetected, rate * x.frames, rate, low, high), ...
          campaign{j, 2});
  end
  same ('runs whose interval holds the expected rate', inside, 27);
  same ('runs expected outside a 95% interval', sprintf ('%.2f', 0.05 * numel (runs)), '1.45');
  x = runs(strcmp ({runs.code}, 'crc8_07') & [runs.m] == 8);
  same ('0x07 at 2^-8, damaged frames', x.damaged, 65906388);
  same ('one undetected in this many damaged', sprintf ('%.0f', x.damaged / x.undetected), '180565');
  same ('2^28 over 256', 2 ^ 28 / 256, 1048576);
  same ('0x1D over 0x07 as counted at 2^-8', sprintf ('%.2f', 3574 / 365), '9.79');
  y = runs(strcmp ({runs.code}, 'crc16_t10dif') & [runs.m] == 8);
  same ('CRC-16, damaged frames over undetected', sprintf ('%.0f', y.damaged / y.undetected), '62138');
  same ('chance of two or more when 0.4698 is expected', sprintf ('%.3f', 1 - exp (-0.4698) * 1.4698), '0.081');

  section ('Runs with no events');
  n = 2 ^ 26;
  same ('0x05 at 2^-10, upper limit', sprintf ('%.3g', -expm1 (log (0.05) / n)), '4.46e-08');
  same ('0x05 at 2^-10, chance of a clean run', sprintf ('%.2f', (1 - missed (dual.usb5, q)) ^ n), '0.31');
  n = 2 ^ 24;
  same ('CRC-32, upper limit', sprintf ('%.3g', -expm1 (log (0.05) / n)), '1.79e-07');
  same ('that limit over 2^-32', sprintf ('%.0f', -expm1 (log (0.05) / n) * 2 ^ 32), '767');
  same ('clean frames needed for a limit of 2^-32', sprintf ('%.4g', -log (0.05) * 2 ^ 32), '1.287e+10');
  same ('minus the logarithm of 0.05', sprintf ('%.4f', -log (0.05)), '2.9957');

  section ('Worked examples and exercises');
  same ('CRC-16 at 16 bits, ones', ones_in (16, hex2dec ('8BB7'), 16), 141);
  m = largest (16, hex2dec ('8BB7'), 512);
  same ('largest row of CRC-16 at 512, fewest levels', sprintf ('%d %d', m, ceil_log2 (m)), '281 9');
  same ('frames for 100 events, 0x07 at 2^-10', sprintf ('%.3g', 100 / missed (dual.crc8_07, q)), '1.43e+10');
  [low, high] = wilson (365, 2 ^ 28);
  same ('interval of 365 events, as events', sprintf ('%.1f %.1f', low * 2 ^ 28, high * 2 ^ 28), '329.4 404.4');
  same ('1000 bytes at 256 bits', sprintf ('%d %.1f', beats (1000, 256), 8000 / beats (1000, 256)), '32 250.0');
  same ('33 bytes at 256 bits', sprintf ('%d %.1f', beats (33, 256), 264 / beats (33, 256)), '2 132.0');
  same ('USB token, 0x05 at 2^-7, term of weight 3', sprintf ('%.3g', 19 * 2 ^ -21 * (1 - 1 / 128) ^ 13), '8.18e-06');
  same ('clean frames for a limit of 1e-9', sprintf ('%.4g', -log (0.05) / 1e-9), '2.996e+09');
  same ('bound on the loop, r = 8 and r = 16', sprintf ('%d %d', ceil_log2 (9), ceil_log2 (17)), '4 5');
  same ('CRC-32C, shared, 512 over 64', sprintf ('%.2f', 2882 / 454), '6.35');

  section ('Smaller statements in the text');
  labels = keys (part);
  total = 0;
  alike = 0;
  for k = 1:numel (labels)
    if (! isempty (strfind (labels{k}, ' shared ')) && ! isempty (strfind (labels{k}, ' generator')))
      total = total + 1;
      alike = alike + isequal (part(labels{k}), part(strrep (labels{k}, ' generator', ' written')));
    end
  end
  same ('shared parts whose gates and levels Yosys confirms', sprintf ('%d of %d', alike, total), '52 of 52');
  same ('rows alone, CRC-16 and CRC-32C at 512', sprintf ('%d/%d %d/%d', ...
        step_of (part, 'crc16_t10dif', 'rows', 512, 'step', 'generator'), ...
        step_of (part, 'crc32c', 'rows', 512, 'step', 'generator')), '4164/9 8226/9');
  same ('CRC-16 at 512, shared after the delay flow and rows after the area flow', sprintf ('%d/%d %d/%d', ...
        step_of (part, 'crc16_t10dif', 'shared', 512, 'step', 'delay'), ...
        step_of (part, 'crc16_t10dif', 'rows', 512, 'step', 'area')), '1520/11 3170/9');
  same ('rows alone, gates a bit at 16, the least', sprintf ('%.1f', a(2) / 16), '13.4');
  kept = arrayfun (@(j) 100 * (1 - step_of (part, 'crc32', 'rows', widths(j), 'step', 'area')(1) / a(j)), 1:7);
  same ('removed by the area flow, percent, least and most', sprintf ('%.1f %.1f', min (kept), max (kept)), '26.3 31.9');
  same ('damaged frames over 256', sprintf ('%.0f', 65906388 / 256), '257447');
  same ('patterns of weight 4 for each one missed by 0x07', sprintf ('%.1f', choose (72, 4) / 8224), '125.1');
  same ('the nine double errors at 2^-10', sprintf ('%.3g', 9 * q ^ 2 * (1 - q) ^ 134), '7.53e-06');
  same ('frames of 2^26 for 100 events', sprintf ('%.0f', 100 / missed (dual.crc8_07, q) / 2 ^ 26), '213');
  printf ('\nAll chapter 58 numbers reproduced.\n');
end

main ();
