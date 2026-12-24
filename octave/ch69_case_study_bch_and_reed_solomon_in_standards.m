% Reproduce the numbers in chapter 69 of Error Correction Coding,
% "Case Study: BCH and Reed-Solomon in Standards", in GNU Octave.
%
%     octave --no-window-system --norc --quiet octave/ch69_case_study_bch_and_reed_solomon_in_standards.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge packages. It is
% the Octave twin of python/ch69_case_study_bch_and_reed_solomon_in_standards.py and
% prints the same lines, which tools/compare-routes.sh checks. Two routes differ from the
% Python script: the decoder solves the key equation with the Euclidean algorithm, and
% the failure probabilities come from the incomplete beta function.

1;

function s = jn (v)
  if (ischar (v))
    s = v;
  elseif (iscell (v))
    s = strjoin (cellfun (@jn, v, 'UniformOutput', false), ' ');
  elseif (isempty (v))
    s = 'none';
  else
    s = strtrim (sprintf ('%d ', v));
  end
end

function same (label, computed, stated)
  c = jn (computed);
  s = jn (stated);
  printf ('  %-66s %-16s %s\n', label, c, s);
  if (! strcmp (c, s))
    printf ('MISMATCH in ''%s'': computed %s, the chapter states %s\n', label, c, s);
    exit (1);
  end
end

function require (label, condition)
  if (condition)
    printf ('  %-66s holds\n', label);
  else
    printf ('  %-66s FAILS\n', label);
    printf ('MISMATCH: ''%s'' does not hold\n', label);
    exit (1);
  end
end

function section (title)
  printf ('\n%s\n', title);
end

function c = each (fmt, v)
  c = arrayfun (@(x) sprintf (fmt, x), v, 'UniformOutput', false);
end

% ------------------------------------------------------------------ fields and codes

function f = field (m, modulus, step)
  % f.exp(i + 1) is beta^i with beta = alpha^step, and f.log inverts it
  f.q = 2 ^ m;
  f.n = f.q - 1;
  f.alpha = zeros (1, f.n);
  x = 1;
  for i = 1:f.n
    f.alpha(i) = x;
    x = 2 * x;
    if (x >= f.q)
      x = bitxor (x, modulus);
    end
  end
  f.exp = f.alpha(mod ((0:f.n - 1) * step, f.n) + 1);
  f.log = zeros (1, f.q);
  f.log(f.exp + 1) = 0:f.n - 1;
  f.primitive = numel (unique (f.alpha)) == f.n && numel (unique (f.exp)) == f.n;
end

function r = mul (f, a, b)
  r = f.exp(mod (f.log(a + 1) + f.log(b + 1), f.n) + 1);
  r = reshape (r, size (f.log(a + 1) + f.log(b + 1)));
  r(a == 0 | b == 0) = 0;
end

function r = power_of (f, i)
  r = reshape (f.exp(mod (i, f.n) + 1), size (i));
end

function r = value (f, p, i)
  % value of p, lowest coefficient first, at beta^i for every entry of the row i
  r = zeros (size (i));
  for k = find (p != 0)
    r = bitxor (r, power_of (f, f.log(p(k) + 1) + i * (k - 1)));
  end
end

function r = times (f, p, q)
  r = zeros (1, numel (p) + numel (q) - 1);
  for i = 1:numel (p)
    at = i:i + numel (q) - 1;
    r(at) = bitxor (r(at), mul (f, p(i), q));
  end
end

function p = trim (p)
  k = find (p != 0, 1, 'last');
  p = p(1:max ([k, 1]));
end

function g = generator (f, b, r)
  g = 1;
  for j = b:b + r - 1
    g = times (f, g, [power_of(f, j), 1]);
  end
end

function word = encode (f, g, message)
  r = numel (g) - 1;
  reg = zeros (1, r);
  top = fliplr (g(1:r));
  for s = message
    fb = bitxor (s, reg(1));
    reg = bitxor ([reg(2:r), 0], mul (f, fb, top));
  end
  word = [message, reg];
end

function s = syndromes (f, word, b, r)
  n = numel (word);
  s = zeros (1, r);
  at = find (word != 0);
  for j = 0:r - 1
    t = power_of (f, f.log(word(at) + 1) + (b + j) * (n - at));
    for w = t
      s(j + 1) = bitxor (s(j + 1), w);
    end
  end
end

function out = decode (f, word, b, r, erased)
  % errors and erasures by the Euclidean algorithm, [] when the word is not corrected
  n = numel (word);
  s = syndromes (f, word, b, r);
  if (! any (s))
    out = word;
    return;
  end
  out = [];
  gamma = 1;
  for i = erased
    gamma = times (f, gamma, [1, power_of(f, n - 1 - i)]);
  end
  t = times (f, s, gamma);
  hi = [zeros(1, r), 1];
  lo = trim (t(1:r));
  vh = 0;
  vl = 1;
  while (any (lo) && 2 * (numel (lo) - 1) >= r + numel (erased))
    while (numel (hi) >= numel (lo) && any (hi))
      gap = numel (hi) - numel (lo);
      c = power_of (f, f.log(hi(end) + 1) - f.log(lo(end) + 1));
      step = [zeros(1, gap), mul(f, c, lo)];
      hi = trim (bitxor (hi, step));
      add = [zeros(1, gap), mul(f, c, vl)];
      len = max (numel (vh), numel (add));
      vh = bitxor ([vh, zeros(1, len - numel (vh))], [add, zeros(1, len - numel (add))]);
    end
    keep = lo;
    lo = hi;
    hi = keep;
    keep = vl;
    vl = trim (vh);
    vh = keep;
  end
  psi = trim (times (f, vl, gamma));
  slope = psi(2:end);
  slope(2:2:end) = 0;
  e = n - 1:-1:0;
  at = find (value (f, psi, -e) == 0);
  if (numel (at) != numel (psi) - 1)
    return;
  end
  y = mul (f, value (f, lo, -e(at)), power_of (f, -f.log(value (f, slope, -e(at)) + 1)));
  y = mul (f, y, power_of (f, e(at) * (1 - b)));
  got = word;
  got(at) = bitxor (got(at), y);
  if (! any (syndromes (f, got, b, r)))
    out = got;
  end
end

function out = stream (count, size_, seed)
  out = zeros (1, count);
  x = seed;
  for i = 1:count
    x = mod (75 * x + 74, 65537);
    out(i) = mod (x, size_);
  end
end

function out = spoil (word, places, size_, seed)
  out = word;
  out(places + 1) = bitxor (out(places + 1), stream (numel (places), size_ - 1, seed) + 1);
end

% ------------------------------------------------------------------ compact disc

function m = most (places, run)
  m = 0;
  for s = -run:places(end)
    m = max (m, sum (places >= s & places < s + run));
  end
end

function disc (f)
  section ('The compact disc');
  require ('0x11d is primitive', f.primitive);
  j = 0:27;
  off = 4 * j + (mod (j, 2) == 0);
  same ('frames of the first eight bytes of an outer word', off(1:8), [1, 4, 9, 12, 17, 20, 25, 28]);
  same ('frame of the last byte', off(end), 108);
  same ('bytes lost with frames 4 to 19', j(off >= 4 & off <= 19), [1, 2, 3, 4]);
  same ('bytes lost with frames 4 to 20', j(off >= 4 & off <= 20), [1, 2, 3, 4, 5]);
  direct = arrayfun (@(b) most (off, b), 1:20);
  same ('longest run of lost frames that hits at most 1, 2, 3, 4 bytes', ...
        arrayfun (@(v) find (direct <= v, 1, 'last'), 1:4), [3, 8, 11, 16]);
  flagged = arrayfun (@(b) most (4 * j, b + 1), 1:20);
  same ('the same when inner words are declared', ...
        arrayfun (@(v) find (flagged <= v, 1, 'last'), 1:4), [3, 7, 11, 15]);
  same ('bytes in 15 frames', 15 * 32, 480);
  same ('milliseconds of 15 frames at 7350 frames a second', sprintf ('%.2f', 15 / 7.35), '2.04');
  same ('millimetres at 1.2 and 1.4 metres a second', each ('%.2f', 15 / 7.35 * [1.2, 1.4]), {'2.45', '2.86'});

  section ('Dividing the work between the two decoders');
  balls = cumsum ([1, 32 * 255, 496 * 255 ^ 2]);
  same ('syndromes accepted when the inner decoder corrects 0, 1, 2 bytes', balls, [1, 8161, 32260561]);
  same ('as a share of 256^4', each ('%.2e', balls / 2 ^ 32), {'2.33e-10', '1.90e-06', '7.51e-03'});
  same ('chance that one of four random words is accepted', ...
        each ('%.2e', 1 - (1 - balls(2:3) / 2 ^ 32) .^ 4), {'7.60e-06', '2.97e-02'});
  same ('damaged inner words allowed with 0, 1, 2 undeclared ones', 4 * (4 - (0:2)), [16, 12, 8]);
  same ('lost frames allowed', 4 * (4 - (0:2)) - 1, [15, 11, 7]);

  g = generator (f, 0, 4);
  same ('exponents of the generator of both codes', f.log(g + 1), [6, 78, 249, 75, 0]);
  word = encode (f, g, stream (24, 256, 1));
  require ('28 bytes with bytes 1 to 4 erased are recovered', ...
           isequal (decode (f, spoil (word, 1:4, 256, 2), 0, 4, 1:4), word));
  require ('two erasures and one error are recovered', ...
           isequal (decode (f, spoil (word, [1, 2, 20], 256, 3), 0, 4, [1, 2]), word));
  same ('rate of the pair', sprintf ('%.4f', 24 / 32), '0.7500');
end

% ------------------------------------------------------------------ DVD

function m = worst_rows (len)
  m = 0;
  for s = 0:181
    row = floor ((s:s + len - 1) / 182) + 1;
    m = max (m, sum (accumarray (row', 1) > 5));
  end
end

function dvd (f)
  section ('The DVD block');
  same ('bytes of data, of the block', [172 * 192, 182 * 208], [33024, 37856]);
  same ('rate', sprintf ('%.4f', 172 * 192 / (182 * 208)), '0.8724');
  same ('burst always corrected, in bytes', 15 * 182 + 2 * 5 + 1, 2741);
  same ('most rows declared, 2741 bytes, 182 starts', worst_rows (2741), 16);
  same ('most rows declared, 2742 bytes, 182 starts', worst_rows (2742), 17);
  same ('bytes with errors only', 8 * 182, 1456);
  same ('channel bits in the row of 182 bytes, sync codes included', 2 * (32 + 1456), 2976);
  same ('millimetres of track', sprintf ('%.2f', 2741 / 182 * 2976 * 133.3e-6), '5.97');
  share = 0;
  for i = 0:5
    share = share + nchoosek (182, i) * 255 ^ i / 256 ^ 10;
  end
  same ('share of random rows that the inner decoder accepts', sprintf ('%.2e', share), '1.40e-03');
  word = encode (f, generator (f, 0, 16), stream (192, 256, 4));
  places = 100:115;
  require ('a column with 16 erased rows is recovered', ...
           isequal (decode (f, spoil (word, places, 256, 5), 0, 16, places), word));
end

% ------------------------------------------------------------------ QR

function qr (f)
  section ('QR symbols');
  data = [32, 65, 205, 69, 41, 220, 46, 128, 236];
  checks = [42, 159, 74, 221, 244, 169, 239, 150, 138, 70, 237, 85, 224, 96, 74, 219, 61];
  word = encode (f, generator (f, 0, 17), data);
  same ('check bytes for the nine data bytes', word(10:end), checks);
  second = [67, 70, 22, 38, 54, 70, 86, 102, 118, 134, 150, 166, 182, 198, 214];
  long = encode (f, generator (f, 0, 18), second);
  same ('check bytes for the block of 15 data bytes', long(16:end), ...
        [175, 80, 155, 64, 178, 45, 214, 233, 65, 209, 12, 155, 117, 31, 140, 214, 27, 187]);
  require ('first exponent 1 gives other check bytes', ! isequal (encode (f, generator (f, 1, 17), data), word));
  places = [0, 3, 4, 9, 10, 17, 21, 25];
  require ('eight wrong codewords of 26 are corrected', ...
           isequal (decode (f, spoil (word, places, 256, 6), 0, 17, []), word));
  same ('codewords, correctable, per cent', {26, 8, sprintf('%.1f', 800 / 26)}, {26, 8, '30.8'});
  same ('version 5-Q, codewords in all and correctable', [2 * 33 + 2 * 34, 4 * 9], [134, 36]);
end

% ------------------------------------------------------------------ interleaved rows

function top = worst (depth, m, bits)
  top = 0;
  for start = 0:depth * m - 1
    s = floor (start / m):floor ((start + bits - 1) / m);
    top = max (top, max (accumarray (mod (s, depth)' + 1, 1)));
  end
end

function interleaved ()
  section ('Interleaved rows');
  names = {'G.709, 16 sub-rows', 'CCSDS, E = 16, I = 1', 'CCSDS, E = 16, I = 5', ...
           'RS(528,514)', 'RS(544,514)', 'RS(544,514), two words'};
  spec = [16, 8, 8, 1017; 1, 16, 8, 121; 5, 16, 8, 633; 1, 7, 10, 61; 1, 15, 10, 141; 2, 15, 10, 291];
  for k = 1:6
    depth = spec(k, 1);
    t = spec(k, 2);
    m = spec(k, 3);
    limit = spec(k, 4);
    same ([names{k}, ': burst always corrected, in bits'], (depth * t - 1) * m + 1, limit);
    same ([names{k}, ': symbols of a word touched, there and one bit on'], ...
          [worst(depth, m, limit), worst(depth, m, limit + 1)], [t, t + 1]);
  end
  same ('G.709: bytes per sub-row for 1024 bits begun inside a byte', ...
        max (accumarray (mod (0:128, 16)' + 1, 1)), 9);
end

% ------------------------------------------------------------------ CCSDS

function space ()
  section ('CCSDS');
  f = field (8, 391, 11);
  require ('0x187 is primitive, and alpha^11 too', f.primitive);
  alog = zeros (1, 256);
  alog(f.alpha + 1) = 0:254;
  half16 = [0, 249, 59, 66, 4, 43, 126, 251, 97, 30, 3, 213, 50, 66, 170, 5, 24];
  half8 = [0, 30, 230, 49, 235, 129, 81, 76, 173];
  g16 = generator (f, 112, 32);
  g8 = generator (f, 120, 16);
  require ('E = 16: all 33 coefficients agree with the printed ones', ...
           isequal (alog(g16 + 1), [half16, half16(16:-1:1)]));
  require ('E = 8: all 17 coefficients agree with the printed ones', ...
           isequal (alog(g8 + 1), [half8, half8(8:-1:1)]));
  T = ['10001101'; '11101111'; '11101100'; '10000110'; '11111010'; '10011001'; '10101111'; '01111011'] - '0';
  u = (0:255)';
  bits = bitand (floor (u ./ 2 .^ (7:-1:0)), 1);
  z = mod (bits * T, 2);
  table = (z * 2 .^ (7:-1:0)')';
  same ('different bytes in the table of the dual basis', numel (unique (table)), 256);
  ok = true;
  for i = 0:7
    x = mul (f, u', f.alpha(mod (117 * i, 255) + 1));
    total = zeros (1, 256);
    for k = 1:8
      total = bitxor (total, x);
      x = mul (f, x, x);
    end
    ok = ok && isequal (total, z(:, i + 1)');
  end
  require ('bit z_i of u is the trace of u alpha^(117 i)', ok);
  word = encode (f, g16, stream (223, 256, 7));
  sent = table(word + 1);
  require ('a word sent in the dual basis fails the check when read as it stands', ...
           any (syndromes (f, sent, 112, 32)));
  back = zeros (1, 256);
  back(table + 1) = 0:255;
  got = back(spoil (sent, 15 * (0:15) + 3, 256, 8) + 1);
  require ('16 wrong bytes are corrected after the change back', isequal (decode (f, got, 112, 32, []), word));
  same ('bits in a codeblock of depth 5', 5 * 255 * 8, 10200);
  same ('rate', sprintf ('%.4f', 223 / 255), '0.8745');
end

% ------------------------------------------------------------------ optical transport

function p = tail (n, t, q)
  % chance of more than t errors among n symbols, by the incomplete beta function
  p = betainc (q, t + 1, n - t);
end

function optical (f)
  section ('The optical transport row');
  same ('bytes in a row, check bytes in a row', [16 * 255, 16 * 16], [4080, 256]);
  g = generator (f, 0, 16);
  data = stream (16 * 239, 256, 9);
  row = zeros (1, 4080);
  words = zeros (16, 255);
  for x = 1:16
    words(x, :) = encode (f, g, data(x:16:end));
    row(x:16:end) = words(x, :);
  end
  require ('the data bytes keep their places in the row', isequal (row(1:3824), data));
  bad = spoil (row, 1001:1128, 256, 10);
  ok = true;
  for x = 1:16
    ok = ok && isequal (decode (f, bad(x:16:end), 0, 16, []), words(x, :));
  end
  require ('a row with 128 wrong bytes in a run is corrected', ok);
  out = zeros (1, 3);
  p = [1e-4, 1e-5, 1e-6];
  for k = 1:3
    s = -expm1 (8 * log1p (-p(k)));
    % the sum of (i/n) C(n,i) s^i (1-s)^(n-i) over i > 8 is s times a tail for n - 1
    out(k) = -expm1 (log1p (-s * tail (254, 7, s)) / 8);
  end
  same ('bit error rate after decoding at 1e-4, 1e-5, 1e-6', each ('%.1e', out), {'5.4e-15', '6.3e-24', '6.4e-33'});
  same ('rate', sprintf ('%.4f', 239 / 255), '0.9373');
end

% ------------------------------------------------------------------ Ethernet

function ethernet ()
  section ('Ethernet');
  f = field (10, 1033, 1);
  require ('0x409 is primitive', f.primitive);
  g = generator (f, 0, 14);
  same ('RS(528,514): g_0 to g_6', g(1:7), [432, 290, 945, 265, 592, 391, 614]);
  same ('RS(528,514): g_7 to g_13', g(8:14), [900, 925, 656, 32, 701, 6, 904]);
  long = encode (f, g, 1023:-1:510);
  same ('check symbols of the example message, first seven', long(515:521), [451, 952, 674, 140, 539, 287, 460]);
  same ('check symbols of the example message, last seven', long(522:528), [438, 559, 883, 542, 885, 930, 191]);
  word = encode (f, generator (f, 0, 30), stream (514, 1024, 11));
  require ('RS(544,514): 15 wrong symbols are corrected', ...
           isequal (decode (f, spoil (word, 36 * (0:14) + 5, 1024, 12), 0, 30, []), word));
  same ('symbols dropped from length 1023', [1023 - 528, 1023 - 544], [495, 479]);
  same ('bits in the words', [5280, 5440], [528 * 10, 544 * 10]);
  same ('rates', each ('%.4f', [514 / 528, 514 / 544]), {'0.9735', '0.9449'});
end

% ------------------------------------------------------------------ DVB-S2

function f = check_table (name, m, table)
  f = field (m, sum (2 .^ table{1}), 1);
  require ([name, ' frame: g_1 is primitive'], f.primitive);
  ok = true;
  for i = 1:12
    p = zeros (1, m + 1);
    p(table{i} + 1) = 1;
    ok = ok && value (f, p, 2 * i - 1) == 0;
  end
  require ([name, ' frame: g_i has the zero alpha^(2i-1), i = 1 to 12'], ok);
end

function satellite ()
  section ('DVB-S2');
  normal = {[0, 2, 3, 5, 16], [0, 1, 4, 5, 6, 8, 16], [0, 2, 3, 4, 5, 7, 8, 9, 10, 11, 16], ...
            [0, 2, 4, 6, 9, 11, 12, 14, 16], [0, 1, 2, 3, 5, 8, 9, 10, 11, 12, 16], ...
            [0, 2, 4, 5, 7, 8, 9, 10, 12, 13, 14, 15, 16], [0, 2, 5, 6, 8, 9, 10, 11, 13, 15, 16], ...
            [0, 1, 2, 5, 6, 8, 9, 12, 13, 14, 16], [0, 5, 7, 9, 10, 11, 16], ...
            [0, 1, 2, 5, 7, 8, 10, 12, 13, 14, 16], [0, 2, 3, 5, 9, 11, 12, 13, 16], ...
            [0, 1, 5, 6, 7, 9, 11, 12, 16]};
  short = {[0, 1, 3, 5, 14], [0, 6, 8, 11, 14], [0, 1, 2, 6, 9, 10, 14], [0, 4, 7, 8, 10, 12, 14], ...
           [0, 2, 4, 6, 8, 9, 11, 13, 14], [0, 3, 7, 8, 9, 13, 14], [0, 2, 5, 6, 7, 10, 11, 13, 14], ...
           [0, 5, 8, 9, 10, 11, 14], [0, 1, 2, 3, 9, 10, 14], [0, 3, 6, 9, 11, 12, 14], [0, 4, 11, 12, 14], ...
           [0, 1, 2, 3, 5, 6, 7, 8, 10, 13, 14]};
  check_table ('normal', 16, normal);
  f = check_table ('short', 14, short);
  same ('check bits, normal frame, t = 8, 10, 12', 16 * [8, 10, 12], [128, 160, 192]);
  same ('from the table: 58320 - 58192 and 16200 - 16008', [58320 - 58192, 16200 - 16008], [128, 192]);
  same ('check bits, short frame, t = 12, and 3240 - 3072', [14 * 12, 3240 - 3072], [168, 168]);
  same ('positions dropped, (3240,3072) and (58320,58192)', [16383 - 3240, 65535 - 58320], [13143, 7215]);
  g = 1;
  for i = 1:12
    p = zeros (1, 15);
    p(short{i} + 1) = 1;
    g = mod (conv (g, p), 2);
  end
  same ('degree of the generator of the short frame', numel (g) - 1, 168);
  word = encode (f, g, stream (3072, 2, 13));
  bad = word;
  at = 270 * (0:11) + 8;
  bad(at) = 1 - bad(at);
  require ('(3240,3072): 12 wrong bits are corrected', isequal (decode (f, bad, 1, 24, []), word));
  same ('rates of (3240,3072) and (58320,58192)', each ('%.4f', [3072 / 3240, 58192 / 58320]), {'0.9481', '0.9978'});
end

% ------------------------------------------------------------------ failure probability

function chances ()
  section ('Chance of more errors than t at symbol error rates 0.01 and 0.001');
  names = {'CD inner (32,28), t = 2', 'DVD inner (182,172), t = 5', 'DVD outer (208,192), t = 8', ...
           'QR version 1-H (26,9), t = 8', 'CCSDS (255,223), t = 16', 'G.709 (255,239), t = 8', ...
           'Ethernet (528,514), t = 7', 'Ethernet (544,514), t = 15'};
  nt = [32, 2; 182, 5; 208, 8; 26, 8; 255, 16; 255, 8; 528, 7; 544, 15];
  stated = {'3.99e-03 4.85e-06', '1.05e-02 3.99e-08', '2.84e-04 1.41e-12', '2.68e-12 3.08e-21', ...
            '1.40e-09 1.06e-25', '1.21e-03 8.73e-12', '1.63e-01 8.96e-08', '1.61e-04 1.37e-18'};
  for k = 1:8
    same (names{k}, each ('%.2e', [tail(nt(k, 1), nt(k, 2), 1e-2), tail(nt(k, 1), nt(k, 2), 1e-3)]), stated{k});
  end
  same ('DVB-S2 (3240,3072), t = 12, at bit error rate 1e-3 and 1e-4', ...
        each ('%.2e', [tail(3240, 12, 1e-3), tail(3240, 12, 1e-4)]), {'3.48e-05', '5.04e-17'});
end

BYTE = field (8, 285, 1);
disc (BYTE);
dvd (BYTE);
qr (BYTE);
interleaved ();
space ();
optical (BYTE);
ethernet ();
satellite ();
chances ();
printf ('\nAll chapter 69 numbers reproduced.\n');
