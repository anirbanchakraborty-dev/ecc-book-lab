% Reproduce every number in chapter 44 of Error Correction Coding,
% "Case Study: Finite Fields in Silicon", in GNU Octave.
%
% Run it from the repository root:
%
%     octave --no-window-system --norc --quiet octave/ch44_case_study_finite_fields_in_silicon.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge
% packages. It is the Octave twin of
% python/ch44_case_study_finite_fields_in_silicon.py and prints the same
% lines, which tools/compare-routes.sh checks.
%
% Each check prints the value computed here beside the value the chapter
% states, and the program stops with exit status 1 at the first pair that
% disagrees. A field element is a whole number whose bit k is the coefficient
% of x^k. RAID-6 works in GF(256) reduced by x^8 + x^4 + x^3 + x^2 + 1
% (0x11D) with generator 0x02, after Anvin. Ethernet's Clause 91 Reed-Solomon
% codes work in GF(1024) reduced by x^10 + x^3 + 1 (0x409), and the
% generator polynomial and example codeword are those of Langhammer's May
% 2012 IEEE P802.3bj slides. AES works in GF(256) reduced by
% x^8 + x^4 + x^3 + x + 1 (0x11B), checked against the worked values of
% FIPS 197. The gate count of a constant multiplier is the XOR count of its
% bit matrix with no sharing between rows: an output bit that is the sum of
% w input bits costs w - 1 two-input XOR gates. The field products run on
% whole arrays at once, so the checks over every byte and every GF(1024)
% constant are exhaustive.

1;


% Constants -------------------------------------------------------------------

function v = P_RAID ()
  v = 285;    % 0x11D, x^8 + x^4 + x^3 + x^2 + 1
end

function v = P_AES ()
  v = 283;    % 0x11B, x^8 + x^4 + x^3 + x + 1
end

function v = P_FEC ()
  v = 1033;   % 0x409, x^10 + x^3 + 1
end

% The RS(528,514) generator coefficients g_0 ... g_14 as Langhammer lists them.
function v = LANGHAMMER_G ()
  v = [432 290 945 265 592 391 614 900 925 656 32 701 6 904 1];
end

% The 14 check symbols of the slides' example codeword, in their order.
function v = LANGHAMMER_PARITY ()
  v = [451 952 674 140 539 287 460 438 559 883 542 885 930 191];
end

% FIPS 197 Appendix B, round 1: the state columns before and after MixColumns.
function M = MIX_IN ()
  M = hex2dec ({'D4' 'BF' '5D' '30'; 'E0' 'B4' '52' 'AE'; ...
                'B8' '41' '11' 'F1'; '1E' '27' '98' 'E5'});
  M = reshape (M, 4, 4)';   % column c is the c-th row above
end

function M = MIX_OUT ()
  M = hex2dec ({'04' '66' '81' 'E5'; 'E0' 'CB' '19' '9A'; ...
                '48' 'F8' 'D3' '7A'; '28' '06' '26' '4C'});
  M = reshape (M, 4, 4)';   % column c is the c-th row above
end


% Printing --------------------------------------------------------------------

function s = num (v)
  s = sprintf ('%d', v);
end

function s = hx (v)
  s = sprintf ('0x%02X', v);
end

function s = row (v)
  s = strjoin (arrayfun (@(x) sprintf ('%02X', x), v(:)', 'UniformOutput', false), ' ');
end

function s = jn (v)
  s = strjoin (arrayfun (@(x) sprintf ('%d', x), v(:)', 'UniformOutput', false), ' ');
end

% A decimal with at most `places` digits after the point and no trailing zeros.
function s = dec (v, places)
  if (nargin < 2)
    places = 5;
  end
  s = sprintf ('%.*f', places, v);
  if (any (s == '.'))
    s = regexprep (s, '0+$', '');
    s = regexprep (s, '\.$', '');
  end
end

function same (label, c, s)
  printf ('  %-62s %-16s %s\n', label, c, s);
  if (~strcmp (c, s))
    printf ('MISMATCH in ''%s'': computed %s, the chapter states %s\n', label, c, s);
    exit (1);
  end
end

function require (label, cond)
  if (cond)
    w = 'holds';
  else
    w = 'FAILS';
  end
  printf ('  %-62s %s\n', label, w);
  if (~cond)
    printf ('MISMATCH: ''%s'' does not hold\n', label);
    exit (1);
  end
end

function section (title)
  printf ('\n%s\n', title);
end


% Polynomials over GF(2) as whole numbers, on whole arrays ---------------------

function d = deg (a)
  if (a == 0)
    d = -1;
  else
    d = numel (dec2bin (a)) - 1;
  end
end

function r = clmul (a, b)
  r = zeros (size (a .* b));
  i = 0;
  while (any (b(:) >= 2^i))
    r = bitxor (r, (a * 2^i) .* bitand (floor (b / 2^i), 1));
    i = i + 1;
  end
end

function a = polymod (a, p)
  d = deg (p);
  top = deg (max (a(:)));
  for k = top:-1:d
    a = bitxor (a, (p * 2^(k - d)) .* bitand (floor (a / 2^k), 1));
  end
end

function r = mulmod (a, b, p)
  r = polymod (clmul (a, b), p);
end

function r = power (a, e, p)
  r = ones (size (a));
  base = a;
  while (e > 0)
    if (mod (e, 2) == 1)
      r = mulmod (r, base, p);
    end
    base = mulmod (base, base, p);
    e = floor (e / 2);
  end
end

function k = order (a, p)
  x = a;
  k = 1;
  while (x ~= 1)
    x = mulmod (x, a, p);
    k = k + 1;
  end
end

% a^(2^m - 2), which is the inverse of a nonzero a and 0 for a = 0.
function r = inverse (a, p)
  r = power (a, 2^deg (p) - 2, p);
  r(a == 0) = 0;
end

% XOR gates of the multiplier by each constant in c, from its bit matrix.
function t = constant_xor (c, p)
  m = deg (p);
  c = c(:);
  cols = mulmod (repmat (c, 1, m), repmat (2.^(0:m - 1), numel (c), 1), p);
  t = zeros (numel (c), 1);
  for i = 0:m - 1
    w = sum (bitand (floor (cols / 2^i), 1), 2);
    t = t + max (w - 1, 0);
  end
end

% AND and XOR gates of the general Mastrovito multiplier, chapter 41.
function [a, x] = mastrovito (p)
  m = deg (p);
  w = sum (dec2bin (p) == '1');
  a = m * m;
  x = (m - 1) * (m + w - 2);
end

% Multiply by 0x02 in the RAID field bit by bit, as Anvin writes it out.
function r = times2_raid_bits (v)
  v = v(:);
  b = bitand (floor (v ./ 2.^(0:7)), 1);
  out = [b(:, 8), b(:, 1), bitxor(b(:, 2), b(:, 8)), bitxor(b(:, 3), b(:, 8)), ...
         bitxor(b(:, 4), b(:, 8)), b(:, 5), b(:, 6), b(:, 7)];
  r = out * (2.^(0:7))';
end

% FIPS 197 XTIMES: multiply by 0x02 in the AES field.
function r = xtime (v)
  r = v * 2;
  r = bitxor (r, 283 * (r >= 256));
end

% The SubBytes affine map: bit i is b_i + b_(i+4) + b_(i+5) + b_(i+6) + b_(i+7) + c_i.
function out = affine (b)
  out = zeros (size (b));
  for i = 0:7
    bit = zeros (size (b));
    for k = [0 4 5 6 7]
      bit = bitxor (bit, bitand (floor (b / 2^mod (i + k, 8)), 1));
    end
    ci = bitand (floor (99 / 2^i), 1);
    out = out + bitxor (bit, ci) * 2^i;
  end
end

function s = sbox (x)
  s = affine (inverse (x, P_AES ()));
end


% RAID-6 ----------------------------------------------------------------------

function [p, q] = pq (data)
  p = 0;
  q = 0;
  for i = 0:numel (data) - 1
    p = bitxor (p, data(i + 1));
    q = bitxor (q, mulmod (power (2, i, P_RAID ()), data(i + 1), P_RAID ()));
  end
end

function q = q_horner (data)
  q = 0;
  for i = numel (data):-1:1
    q = bitxor (mulmod (q, 2, P_RAID ()), data(i));
  end
end

function [a, b] = ab (x, y)
  gyx = power (2, y - x, P_RAID ());
  den = inverse (bitxor (gyx, 1), P_RAID ());
  a = mulmod (gyx, den, P_RAID ());
  b = mulmod (power (2, mod (255 - x, 255), P_RAID ()), den, P_RAID ());
end

function [dx, dy] = recover_two (data, p, q, x, y)
  z = data;
  z(x + 1) = 0;
  z(y + 1) = 0;
  [pxy, qxy] = pq (z);
  [a, b] = ab (x, y);
  dx = bitxor (mulmod (a, bitxor (p, pxy), P_RAID ()), mulmod (b, bitxor (q, qxy), P_RAID ()));
  dy = bitxor (bitxor (p, pxy), dx);
end

function check_raid_field ()
  P = P_RAID ();
  section ('The RAID-6 field, 0x11D with g = 0x02');
  same ('order of 0x02 in the RAID field', num (order (2, P)), '255');
  v = (0:255)';
  require ('Anvin''s bitwise times-0x02 equals the field product, all 256 bytes', ...
           all (times2_raid_bits (v) == mulmod (v, 2, P)));
  same ('XOR gates in the times-0x02 circuit, RAID field', num (constant_xor (2, P)), '3');
  same ('0x02 to the 8th, RAID field', hx (power (2, 8, P)), '0x1D');
  same ('0x02^7 + 0x02^3 + 0x02^2 + 0x01', ...
        hx (bitxor (bitxor (power (2, 7, P), power (2, 3, P)), bitxor (power (2, 2, P), 1))), '0x8D');
  t = v;
  for k = 1:4
    t = mulmod (t, 2, P);
  end
  t = mulmod (bitxor (t, v), 2, P);
  t = bitxor (mulmod (mulmod (bitxor (t, v), 2, P), 2, P), v);
  require ('(((A 02^4 + A) 02 + A) 02^2 + A) = A 0x8D, all 256 bytes', all (t == mulmod (v, 141, P)));
  same ('XOR gates of the chain: 7 doublings and 3 byte additions', num (7 * 3 + 3 * 8), '45');
  same ('XOR gates of the times-0x8D bit matrix', num (constant_xor (141, P)), '20');
  [ag, xg] = mastrovito (P);
  same ('general multiplier for 0x11D, chapter 41', sprintf ('%d AND %d XOR', ag, xg), '64 AND 77 XOR');
  same ('gates in the general multiplier', num (ag + xg), '141');
end

function check_raid6 ()
  P = P_RAID ();
  section ('RAID-6 on the stripe 52 41 49 44');
  data = double ('RAID');
  same ('the stripe D_0 D_1 D_2 D_3', row (data), '52 41 49 44');
  [p, q] = pq (data);
  same ('P = D_0 + D_1 + D_2 + D_3', hx (p), '0x1E');
  same ('Q = D_0 + g D_1 + g^2 D_2 + g^3 D_3', hx (q), '0xF3');
  same ('Q by Horner''s rule', hx (q_horner (data)), '0xF3');
  same ('g^1, g^2, g^3', row ([power(2, 1, P), power(2, 2, P), power(2, 3, P)]), '02 04 08');
  terms = zeros (1, 4);
  for i = 0:3
    terms(i + 1) = mulmod (power (2, i, P), data(i + 1), P);
  end
  same ('the four terms g^i D_i', row (terms), '52 82 39 1A');
  horner = zeros (1, 4);
  acc = 0;
  for i = 4:-1:1
    acc = bitxor (mulmod (acc, 2, P), data(i));
    horner(5 - i) = acc;
  end
  same ('the Q register after D_3, D_2, D_1, D_0', row (horner), '44 C1 DE F3');

  % D_2 and P lost: Anvin's equations (3) to (5).
  z = data;
  z(3) = 0;
  [~, qx] = pq (z);
  same ('Q_x, Q recomputed with D_2 = 0', hx (qx), '0xCA');
  same ('Q + Q_x', hx (bitxor (q, qx)), '0x39');
  gm2 = power (2, 253, P);
  same ('g^-2 = g^253', hx (gm2), '0x47');
  require ('g^2 g^253 = 1', mulmod (power (2, 2, P), gm2, P) == 1);
  d2 = mulmod (bitxor (q, qx), gm2, P);
  same ('D_2 = (Q + Q_x) g^-2', hx (d2), '0x49');
  z(3) = d2;
  [pz, ~] = pq (z);
  same ('P rebuilt from the repaired stripe', hx (pz), '0x1E');

  % D_0 and D_2 lost: Anvin's equations (6) to (20).
  z = data;
  z(1) = 0;
  z(3) = 0;
  [pxy, qxy] = pq (z);
  same ('P_xy, P with D_0 = D_2 = 0', hx (pxy), '0x05');
  same ('Q_xy, Q with D_0 = D_2 = 0', hx (qxy), '0x98');
  same ('P + P_xy', hx (bitxor (p, pxy)), '0x1B');
  same ('Q + Q_xy', hx (bitxor (q, qxy)), '0x6B');
  g2 = power (2, 2, P);
  same ('g^(y-x) = g^2', hx (g2), '0x04');
  same ('g^(y-x) + 1', hx (bitxor (g2, 1)), '0x05');
  same ('(g^(y-x) + 1)^-1', hx (inverse (bitxor (g2, 1), P)), '0xA7');
  [a, b] = ab (0, 2);
  same ('A for x = 0, y = 2', hx (a), '0xA6');
  same ('B for x = 0, y = 2', hx (b), '0xA7');
  same ('A (P + P_xy)', hx (mulmod (a, bitxor (p, pxy), P)), '0x1C');
  same ('B (Q + Q_xy)', hx (mulmod (b, bitxor (q, qxy), P)), '0x4E');
  [dx, dy] = recover_two (data, p, q, 0, 2);
  same ('D_0 = A (P + P_xy) + B (Q + Q_xy)', hx (dx), '0x52');
  same ('D_2 = (P + P_xy) + D_0', hx (dy), '0x49');
  [a13, b13] = ab (1, 3);
  same ('A for x = 1, y = 3, chapter 43', hx (a13), '0xA6');
  same ('B for x = 1, y = 3, chapter 43', hx (b13), '0xDD');
  same ('XOR gates of the times-A and times-B multipliers', ...
        sprintf ('%d %d', constant_xor (a, P), constant_xor (b, P)), '26 24');
  ok = true;
  for x = 0:3
    for y = x + 1:3
      [rx, ry] = recover_two (data, p, q, x, y);
      ok = ok && rx == data(x + 1) && ry == data(y + 1);
    end
  end
  require ('every pair of lost data disks of the stripe is rebuilt', ok);
  g = 1;
  nonzero = true;
  for k = 1:254
    g = mulmod (g, 2, P);
    nonzero = nonzero && g ~= 1;
  end
  require ('g^(y-x) + 1 is nonzero for every pair 0 <= x < y <= 254', nonzero);
end


% Ethernet RS-FEC -------------------------------------------------------------

% (x - alpha^0)(x - alpha^1)...(x - alpha^(nroots - 1)), coefficients low to high.
function g = generator (nroots)
  P = P_FEC ();
  g = 1;
  for i = 0:nroots - 1
    r = power (2, i, P);
    g = bitxor ([0, g], [mulmod(g, r, P), 0]);
  end
end

% The remainder of m(x) x^(n-k) by g(x), message fed from the highest degree.
function par = encode (msg, g)
  P = P_FEC ();
  nk = numel (g) - 1;
  reg = zeros (1, nk);
  for s = msg
    fb = bitxor (s, reg(nk));
    reg = bitxor ([0, reg(1:nk - 1)], mulmod (fb, g(1:nk), P));
  end
  par = fliplr (reg);
end

% S_j = c(alpha^j) for every j in js at once, by Horner's rule from the top symbol.
function s = syndromes (word, js)
  P = P_FEC ();
  a = zeros (size (js));
  for k = 1:numel (js)
    a(k) = power (2, js(k), P);
  end
  s = zeros (size (js));
  for c = word
    s = bitxor (mulmod (s, a, P), c);
  end
end

function check_fec_field ()
  P = P_FEC ();
  section ('The Clause 91 field, x^10 + x^3 + 1');
  same ('the field polynomial', hx (P), '0x409');
  same ('order of alpha = x', num (order (2, P)), '1023');
  same ('XOR gates in the times-alpha circuit', num (constant_xor (2, P)), '1');
  [ag, xg] = mastrovito (P);
  same ('general GF(1024) multiplier, chapter 41', sprintf ('%d AND %d XOR', ag, xg), '100 AND 99 XOR');
end

function check_fec_codes ()
  P = P_FEC ();
  section ('RS(528,514) and RS(544,514)');
  g14 = generator (14);
  same ('degree of the RS(528,514) generator', num (numel (g14) - 1), '14');
  same ('g_0 ... g_14, low degree first', jn (g14), jn (LANGHAMMER_G ()));
  same ('g_0 in hexadecimal', sprintf ('0x%03X', g14(1)), '0x1B0');
  same ('g_10 = alpha^5', num (g14(11)), num (power (2, 5, P)));
  msg = 1023:-1:510;
  same ('message symbols, 1023 down to 510', num (numel (msg)), '514');
  parity = encode (msg, g14);
  same ('the 14 check symbols', jn (parity), jn (LANGHAMMER_PARITY ()));
  word = [msg, parity];
  same ('codeword length', num (numel (word)), '528');
  require ('S_0 ... S_13 of the example codeword are all zero', all (syndromes (word, 0:13) == 0));
  bad = word;
  bad(1) = bitxor (bad(1), 1);
  same ('S_0 after flipping one bit of the first symbol', num (syndromes (bad, 0)), '1');
  g30 = generator (30);
  same ('degree of the RS(544,514) generator', num (numel (g30) - 1), '30');
  same ('g_0 and g_29 of the RS(544,514) generator', sprintf ('%d %d', g30(1), g30(30)), '523 575');

  xors = constant_xor (g14(1:14), P)';
  same ('XOR gates of the constant multipliers g_0 ... g_13', jn (xors), ...
        '35 7 48 32 29 27 31 37 50 34 5 48 13 60');
  same ('their total', num (sum (xors)), '456');
  same ('fewest and most among them', sprintf ('%d %d', min (xors), max (xors)), '5 60');
  same ('total for the 30 multipliers of RS(544,514)', num (sum (constant_xor (g30(1:30), P))), '1160');
  allx = constant_xor (1:1023, P);
  same ('mean XOR gates over all 1,023 nonzero constants', dec (sum (allx) / 1023, 2), '40.05');
  same ('most XOR gates of any constant', num (max (allx)), '69');
  [ag, xg] = mastrovito (P);
  same ('14 general multipliers instead', sprintf ('%d AND %d XOR', 14 * ag, 14 * xg), '1400 AND 1386 XOR');
end

function check_fec_rates ()
  section ('Lane rates and symbols per clock');
  r528 = (257 * 528) / (256 * 514);
  same ('257/256 x 528/514', dec (r528), '1.03125');
  require ('257/256 x 528/514 = 66/64', 257 * 528 * 64 == 66 * 256 * 514);
  same ('100 Gb/s x 1.03125 over 4 lanes, Gb/s', dec (100 * r528 / 4), '25.78125');
  same ('bits in one FEC frame of 20 transcoded blocks', num (20 * 257), '5140');
  same ('message symbols of 10 bits in 5,140 bits', num (floor (5140 / 10)), '514');
  same ('bits in an RS(528,514) codeword', num (528 * 10), '5280');
  same ('bits of 80 64b/66b blocks', num (80 * 66), '5280');
  same ('64-bit words carried by 20 transcoded blocks', num (20 * 4), '80');
  same ('check bits of RS(528,514)', num (14 * 10), '140');
  r544 = (257 * 544) / (256 * 514);
  same ('257/256 x 544/514', dec (r544), '1.0625');
  same ('bits in an RS(544,514) codeword', num (544 * 10), '5440');
  same ('check bits of RS(544,514)', num (30 * 10), '300');
  same ('100 Gb/s x 1.0625 over 4 lanes, Gb/s', dec (100 * r544 / 4), '26.5625');
  same ('25.78125 x 544/528', dec (25.78125 * 544 / 528), '26.5625');
  same ('400 Gb/s x 1.0625 over 8 lanes, Gb/s', dec (400 * r544 / 8), '53.125');
  same ('PAM4 symbol rate of a 53.125 Gb/s lane, GBd', dec (53.125 / 2), '26.5625');
  same ('t for RS(528,514) and RS(544,514)', sprintf ('%d %d', (528 - 514) / 2, (544 - 514) / 2), '7 15');
  same ('minimum distance n - k + 1', sprintf ('%d %d', 528 - 514 + 1, 544 - 514 + 1), '15 31');
  line = 100 * r528;
  same ('100GBASE-R line rate after FEC, Gb/s', dec (line), '103.125');
  sym = line / 10;
  same ('10-bit symbols per second, in billions', dec (sym), '10.3125');
  same ('symbols per clock at 644.53125 MHz', num (sym * 1000 / 644.53125), '16');
  same ('constant multipliers, 14 syndromes at 16 symbols per clock', num (14 * 16), '224');
  same ('constant multipliers, 30 syndromes at 16 symbols per clock', num (30 * 16), '480');
  same ('constant multipliers, 14 check symbols at 16 per clock', num (14 * 16), '224');
  line400 = 400 * r544;
  same ('400GBASE-R line rate after FEC, Gb/s', dec (line400), '425');
  same ('symbols per clock at 664.0625 MHz', num ((line400 / 10) * 1000 / 664.0625), '64');
  same ('symbols per clock for each of two interleaved codewords', num (floor (64 / 2)), '32');
  same ('syndrome multipliers for two codewords at 32 per clock', num (2 * 30 * 32), '1920');
end


% AES -------------------------------------------------------------------------

% FIPS 197 equation (5.7): each output byte is 02 a_i + 03 a_(i+1) + a_(i+2) + a_(i+3).
function out = mix_direct (col)
  out = zeros (1, 4);
  for i = 0:3
    a0 = col(mod (i, 4) + 1);
    a1 = col(mod (i + 1, 4) + 1);
    a2 = col(mod (i + 2, 4) + 1);
    a3 = col(mod (i + 3, 4) + 1);
    out(i + 1) = bitxor (bitxor (bitxor (xtime (a0), xtime (a1)), bitxor (a1, a2)), a3);
  end
end

% The same product with one shared sum: b_i = a_i + t + 02 (a_i + a_(i+1)).
function out = mix_shared (col)
  t = bitxor (bitxor (col(1), col(2)), bitxor (col(3), col(4)));
  out = zeros (1, 4);
  for i = 0:3
    ai = col(i + 1);
    an = col(mod (i + 1, 4) + 1);
    out(i + 1) = bitxor (bitxor (ai, t), xtime (bitxor (ai, an)));
  end
end

function check_aes ()
  P = P_AES ();
  section ('The AES S-box and MixColumns, 0x11B');
  same ('order of 0x02 in the AES field', num (order (2, P)), '51');
  same ('order of 0x03 in the AES field', num (order (3, P)), '255');
  same ('inverse of 0x53', hx (inverse (83, P)), '0xCA');
  same ('affine map of 0xCA', hx (affine (202)), '0xED');
  same ('S(0x53)', hx (sbox (83)), '0xED');
  same ('S(0x00) and S(0x01)', row (sbox ([0 1])), '63 7C');
  require ('the S-box is a permutation of the 256 bytes', isequal (sort (sbox (0:255)), 0:255));
  same ('SubBytes of the column 19 3D E3 BE', row (sbox (hex2dec ({'19' '3D' 'E3' 'BE'})')), 'D4 27 11 AE');
  chain = zeros (1, 8);
  chain(1) = 87;
  for k = 2:8
    chain(k) = xtime (chain(k - 1));
  end
  same ('0x57 times 01, 02, 04, ..., 80', row (chain), '57 AE 47 8E 07 0E 1C 38');
  same ('0x57 times 0x13 = 57 + AE + 07', hx (bitxor (bitxor (87, chain(2)), chain(5))), '0xFE');
  same ('0x57 times 0x13, field product', hx (mulmod (87, 19, P)), '0xFE');
  same ('XOR gates of xtime, AES field', num (constant_xor (2, P)), '3');
  same ('XOR gates of times 0x03, AES field', num (constant_xor (3, P)), '11');
  MI = MIX_IN ();
  MO = MIX_OUT ();
  for c = 1:4
    same (['MixColumns of ' row(MI(:, c))], row (mix_direct (MI(:, c)')), row (MO(:, c)));
  end
  basis_ok = true;
  for bit = 0:31
    col = zeros (1, 4);
    col(floor (bit / 8) + 1) = 2^mod (bit, 8);
    basis_ok = basis_ok && isequal (mix_direct (col), mix_shared (col));
  end
  require ('the shared-sum form equals equation (5.7) on all 32 unit columns', basis_ok);
  require ('so on every column, since both are linear over GF(2)', basis_ok);
  direct = 4 * 3 + 4 * 4 * 8;
  same ('XOR gates per column, direct: 4 xtimes and 16 byte additions', num (direct), '140');
  shared = 3 * 8 + 4 * 8 + 4 * 3 + 4 * 2 * 8;
  same ('XOR gates per column, shared sum', num (shared), '132');
  same ('XOR gates for the four columns of a round, shared sum', num (4 * shared), '528');
  a = MI(:, 1)';
  t = bitxor (bitxor (a(1), a(2)), bitxor (a(3), a(4)));
  same ('column sum t of D4 BF 5D 30', hx (t), '0x06');
  same ('pair sum a0 + a1', hx (bitxor (a(1), a(2))), '0x6B');
  same ('xtime(a0 + a1)', hx (xtime (bitxor (a(1), a(2)))), '0xD6');
  same ('b0 = xtime(a0 + a1) + t + a0', hx (bitxor (bitxor (xtime (bitxor (a(1), a(2))), t), a(1))), '0x04');
  same ('xtime(D4), xtime(BF) and their sum', ...
        [hx(xtime (a(1))) ' ' hx(xtime (a(2))) ' ' hx(bitxor (xtime (a(1)), xtime (a(2))))], '0xB3 0x65 0xD6');
end

function check_gate_counts ()
  section ('S-box gate counts');
  xw = 7 / 4;
  merged = 94 * xw + 34 + 6 + 2 * 3 / 4 + 16 * 7 / 4;
  same ('Canright, merged S-box and inverse, NAND equivalents', dec (merged), '234');
  same ('saving, per cent', dec (100 * (294 - 234) / 294, 1), '20.4');
  same ('Canright, S-box alone: 80 XOR + 34 NAND + 6 NOR', dec (80 * xw + 34 + 6), '180');
  same ('Canright, inverse S-box alone: 81 XOR + 34 NAND + 6 NOR', dec (81 * xw + 34 + 6), '181.75');
  same ('Canright, inverter at gate level: 56 XOR + 34 NAND + 6 NOR', dec (56 * xw + 34 + 6), '138');
  same ('chapter 42, direct S-box gates: 394 XOR + 256 AND', num (394 + 256), '650');
  same ('chapter 42, composite S-box gates: 119 XOR + 80 AND', num (119 + 80), '199');
  same ('ratio of the two', dec (650 / 199, 2), '3.27');
  [ag, xg] = mastrovito (P_AES ());
  same ('general GF(256) multiplier for 0x11B, chapter 41', sprintf ('%d AND %d XOR', ag, xg), '64 AND 77 XOR');
  same ('gates of a general GF(256) multiplier per xtime gate', dec ((ag + xg) / 3, 0), '47');
end


check_raid_field ();
check_raid6 ();
check_fec_field ();
check_fec_codes ();
check_fec_rates ();
check_aes ();
check_gate_counts ();
printf ('\nAll chapter 44 numbers reproduced.\n');
