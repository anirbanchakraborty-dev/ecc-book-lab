% Reproduce every number in chapter 51 of Error Correction Coding,
% "CRC Codes", in GNU Octave.
%
% Run it from the repository root:
%
%     octave --no-window-system --norc --quiet octave/ch51_crc_codes.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge
% packages. It is the Octave twin of python/ch51_crc_codes.py and prints the
% same lines, which tools/compare-routes.sh checks.
%
% Each check prints the value computed here beside the value the chapter
% states, and the program stops with exit status 1 at the first pair that
% disagrees. A polynomial over GF(2) is a whole number whose bit i is the
% coefficient of x^i, held in a double, which is exact below 2^53. Products are
% reduced as they are formed, so nothing here grows past 48 bits.
%
% The searches over words of weight four keep the syndromes seen so far in a
% table of 2^24 flags, addressed by their low 24 bits. A flag that is off rules
% a sum out at once, and only the few sums that find one on are compared in
% full.
1;

function same (label, c, s)
  if (isnumeric (c) || islogical (c))
    c = jn (c);
  end
  printf ('  %-66s %-16s %s\n', label, c, s);
  if (! strcmp (c, s))
    printf ("MISMATCH in '%s': computed %s, the chapter states %s\n", label, c, s);
    exit (1);
  end
end

function require (label, ok)
  if (ok)
    word = 'holds';
  else
    word = 'FAILS';
  end
  printf ('  %-66s %s\n', label, word);
  if (! ok)
    printf ("MISMATCH: '%s' does not hold\n", label);
    exit (1);
  end
end

function section (name)
  printf ('\n%s\n', name);
end

function s = jn (v)
  s = strtrim (sprintf ('%d ', v));
end

% Binary polynomials

function d = degree (a)
  d = -1;
  while (a >= 1)
    a = floor (a / 2);
    d++;
  end
end

function w = weight (a)
  w = zeros (size (a));
  while (any (a(:) > 0))
    w += mod (a, 2);
    a = floor (a / 2);
  end
end

function [q, a] = polydiv (a, g)
  q = 0;
  r = degree (g);
  while (degree (a) >= r)
    shift = degree (a) - r;
    q += 2 ^ shift;
    a = bitxor (a, g * 2 ^ shift);
  end
end

% The remainder of every entry of a, whose degrees are at most top.
function a = polymod (a, g, top)
  r = degree (g);
  for d = top:-1:r
    hit = bitand (a, 2 ^ d) != 0;
    a(hit) = bitxor (a(hit), g * 2 ^ (d - r));
  end
end

function s = timesx (s, g, r)
  s = 2 * s;
  if (s >= 2 ^ r)
    s = bitxor (s, g);
  end
end

function out = mulmod (a, b, g)
  r = degree (g);
  out = 0;
  for i = degree (b):-1:0
    out = timesx (out, g, r);
    if (mod (floor (b / 2 ^ i), 2))
      out = bitxor (out, a);
    end
  end
end

function out = powmod (e, g)
  r = degree (g);
  out = 1;
  for i = degree (e):-1:0
    out = mulmod (out, out, g);
    if (mod (floor (e / 2 ^ i), 2))
      out = timesx (out, g, r);
    end
  end
end

function e = order (g, multiple)
  if (powmod (multiple, g) != 1)
    e = 0;
    return
  end
  e = multiple;
  for p = unique (factor (multiple))
    while (mod (e, p) == 0 && powmod (e / p, g) == 1)
      e /= p;
    end
  end
end

function ok = primitive (g)
  top = 2 ^ degree (g) - 1;
  ok = order (g, top) == top;
end

function e = order_by_steps (g)
  r = degree (g);
  s = timesx (1, g, r);
  e = 1;
  while (s != 1)
    s = timesx (s, g, r);
    e++;
  end
end

function out = reflect (v, width)
  out = bin2dec (fliplr (dec2bin (v, width)));
end

function k = koopman (g)
  k = floor (g / 2);
end

function out = syndromes (g, n)
  r = degree (g);
  s = 1;
  out = zeros (1, n);
  for i = 1:n
    out(i) = s;
    s = timesx (s, g, r);
  end
end

% Hamming distance against length

% Whether errors at position 0 and at w - 1 other places below n can add to 0.
function ok = reaches (s, n, w)
  v = s(2:n);
  half = floor (w / 2);
  A = sums (v, half);
  B = sums (v, w - 1 - half);
  ok = any (ismember (bitxor (1, A), B));
end

function out = sums (v, k)
  c = nchoosek (1:numel (v), k);
  out = v(c(:, 1));
  for i = 2:k
    out = bitxor (out, v(c(:, i)));
  end
end

function n = shortest (g, w, limit)
  s = syndromes (g, limit);
  n = Inf;
  if (w == 3)
    [tf, loc] = ismember (bitxor (1, s(2:end)), s(2:end));
    at = find (tf);
    if (! isempty (at))
      n = min (max (at, loc(at))) + 1;
    end
  elseif (w == 4)
    n = four_search (s, limit, false);
  elseif (reaches (s, limit, w))
    lo = w - 1;
    hi = limit;
    while (hi - lo > 1)
      mid = floor ((lo + hi) / 2);
      if (reaches (s, mid, w))
        hi = mid;
      else
        lo = mid;
      end
    end
    n = hi;
  end
end

% Words of weight four: the shortest length, or the number up to length n.
function out = four_search (s, n, counting)
  s = uint32 (s);
  mask = uint32 (2 ^ 24 - 1);
  low = double (bitand (s, mask)) + 1;
  flags = false (1, 2 ^ 24);
  total = 0;
  for c = 2:n
    t = bitxor (s(c), uint32 (1));
    rest = bitxor (s(2:c - 1), t);
    maybe = flags(bitand (rest, mask) + 1);
    if (any (maybe))
      hits = sum (ismember (rest(maybe), s(2:c - 1)));
      if (hits && ! counting)
        out = c;
        return
      end
      total += hits / 2 * (n - c + 1);
    end
    flags(low(c)) = true;
  end
  out = ifelse_ (counting, total, Inf);
end

function v = ifelse_ (c, a, b)
  if (c)
    v = a;
  else
    v = b;
  end
end

function out = profile (g, limits, period)
  r = degree (g);
  best = period + 1;
  out = best - 1 - r;
  for i = 1:numel (limits)
    best = min (best, shortest (g, i + 2, min (limits(i), best)));
    out(end + 1) = max (best - 1 - r, 0);
  end
end

function out = full_profile (g)
  out = profile (g, 2 ^ 17 * ones (1, weight (g) - 3), order_by_steps (g));
end

function n = weight_four_words (g, n)
  n = four_search (syndromes (g, n), n, true);
end

% a(w + 1) codewords of weight w among the 2^k with k data bits
function a = weights (g, k)
  q = 0:2 ^ k - 1;
  words = zeros (size (q));
  for i = 0:degree (g)
    if (mod (floor (g / 2 ^ i), 2))
      words = bitxor (words, q * 2 ^ i);
    end
  end
  w = weight (words);
  a = zeros (1, k + degree (g) + 1);
  for i = 0:numel (a) - 1
    a(i + 1) = sum (w == i);
  end
end

function n = words_of_weight (g, len, w)
  n = sum (sums (syndromes (g, len), w) == 0);
end

function n = escaping_bursts (g, b)
  if (b == 1)
    n = 0;
  else
    m = 2 ^ (b - 1) + 1 + 2 * (0:2 ^ (b - 2) - 1);
    n = sum (polymod (m, g, b - 1) == 0);
  end
end

% The CRC as standards state it

function c = crc (width, poly, init, refin, refout, xorout)
  c = struct ('width', width, 'poly', poly, 'init', init, 'refin', refin, 'refout', refout, 'xorout', xorout, 'g', 2 ^ width + poly);
end

function b = data_bits (c, data)
  M = mod (floor (data(:) ./ 2 .^ (0:7)), 2);
  if (! c.refin)
    M = fliplr (M);
  end
  b = reshape (M.', 1, []);
end

function reg = register (c, bits)
  reg = c.init;
  top = 2 ^ (c.width - 1);
  for bit = bits
    out = reg >= top;
    reg = 2 * (reg - out * top);
    if (out != bit)
      reg = bitxor (reg, c.poly);
    end
  end
end

function v = finish (c, reg)
  if (c.refout)
    reg = reflect (reg, c.width);
  end
  v = bitxor (reg, c.xorout);
end

function v = value (c, data)
  v = finish (c, register (c, data_bits (c, data)));
end

function b = check_bits (c, v)
  b = dec2bin (v, c.width) - '0';
  if (c.refout)
    b = fliplr (b);
  end
end

function f = frame_of (c, data)
  f = [data_bits(c, data), check_bits(c, value (c, data))];
end

function v = residue (c, data)
  v = register (c, frame_of (c, data));
  if (c.refout)
    v = reflect (v, c.width);
  end
end

function v = table_step (rev, v)
  odd = mod (v, 2);
  v = floor (v / 2);
  if (odd)
    v = bitxor (v, rev);
  end
end

function rows = byte_steps (c, data)
  rev = reflect (c.poly, 32);
  reg = 2 ^ 32 - 1;
  rows = zeros (numel (data), 2);
  for i = 1:numel (data)
    index = bitxor (mod (reg, 256), data(i));
    entry = index;
    for k = 1:8
      entry = table_step (rev, entry);
    end
    reg = bitxor (floor (reg / 256), entry);
    rows(i, :) = [index, reg];
  end
end

function p = undetected (a, p1)
  n = numel (a) - 1;
  w = 1:n;
  p = sum (a(2:end) .* p1 .^ w .* (1 - p1) .^ (n - w));
end

function s = hex (v, digits)
  s = dec2hex (v, digits);
end

function n = fewest (c)
  r = c.width;
  p = 1;
  n = 0;
  do
    p = timesx (p, c.g, r);
    n++;
  until (mulmod (c.init, bitxor (p, 1), c.g) == 0)
end

function lists (name, g, limits, period, stated)
  same ([name, ': longest data words for HD 3, 4, 5, ...'], profile (g, limits, period), stated);
end

ONES = 2 ^ 32 - 1;
G32 = hex2dec ('104C11DB7');
G32C = hex2dec ('11EDC6F41');
K61 = 2 * hex2dec ('BA0DC66B') + 1;
P32 = G32 - 2 ^ 32;
CRC32 = crc (32, P32, ONES, true, true, ONES);
CRC32C = crc (32, G32C - 2 ^ 32, ONES, true, true, ONES);
BZIP2 = crc (32, P32, ONES, false, false, ONES);
MPEG2 = crc (32, P32, ONES, false, false, 0);
USB5 = crc (5, 5, 31, true, true, 31);
USB16 = crc (16, hex2dec ('8005'), 65535, true, true, 65535);
MODBUS = crc (16, hex2dec ('8005'), 65535, true, true, 0);
ARC = crc (16, hex2dec ('8005'), 0, true, true, 0);
X25 = crc (16, hex2dec ('1021'), 65535, true, true, 65535);
XMODEM = crc (16, hex2dec ('1021'), 0, false, false, 0);
IBM3740 = crc (16, hex2dec ('1021'), 65535, false, false, 0);
SMBUS = crc (8, 7, 0, false, false, 0);
MAXIM = crc (8, hex2dec ('31'), 0, true, true, 0);
J1850 = crc (8, hex2dec ('1D'), 255, false, false, 255);
AUTOSAR = crc (8, hex2dec ('2F'), 255, false, false, 255);
I432 = crc (8, 7, 0, false, false, hex2dec ('55'));
TEXT = double ('123456789');
MTU = 12112;

printf ('Chapter 51, CRC Codes\n');
printf ('  %-66s %-16s chapter\n', '', 'computed');

section ('A sixteen-bit frame');
token = bin2dec ('10100001000');
check = polymod (token * 32, 37, 15);
same ('check bits of 10100001000 from x^5 + x^2 + 1', dec2bin (check, 5), '01110');
require ('the 16-bit frame is a multiple of the generator', polymod (token * 32 + check, 37, 15) == 0);
same ('order of x modulo x^5 + x^2 + 1', order_by_steps (37), '31');
same ('order of x modulo x^5 + x^3 + x + 1', order_by_steps (43), '15');
same ('remainders of x^15 + 1 by the two generators', [polymod(32769, 37, 15), polymod(32769, 43, 15)], '30 0');
usb = weights (37, 11);
itu = weights (43, 11);
same ('CRC-5-USB, 11 data bits: words of weight 2, 3 and 4', usb(3:5), '0 19 60');
same ('CRC-5 0x0B, 11 data bits: words of weight 2, 3 and 4', itu(3:5), '1 0 133');
same ('P_ud at bit error rate 0.001, CRC-5-USB', sprintf ('%.2e', undetected (usb, 1e-3)), '1.88e-08');
same ('P_ud at bit error rate 0.001, CRC-5 0x0B', sprintf ('%.2e', undetected (itu, 1e-3)), '9.86e-07');

section ('Bursts');
names = {'x^8 + x^2 + x + 1', 'x^8 + x^4 + x^3 + x^2 + 1'};
gens = [263, 285];
for i = 1:2
  counts = arrayfun (@(b) escaping_bursts (gens(i), b), 1:14);
  same ([names{i}, ': escaping bursts, lengths 1 to 8'], counts(1:8), '0 0 0 0 0 0 0 0');
  same ([names{i}, ': escaping bursts, lengths 9 to 14'], counts(9:14), '1 1 2 4 8 16');
end
same ('bursts of length 9 and 10 with a fixed start', [2 ^ 7, 2 ^ 8], '128 256');
same ('one burst of 33 bits in so many escapes a 32-bit CRC', 2 ^ 31, '2147483648');
same ('one longer burst in so many', 2 ^ 32, '4294967296');

section ('Primitive, or x + 1 times primitive');
require ('x^32 + x^26 + ... + x + 1 (CRC-32) is primitive', primitive (G32));
[quotient, rest] = polydiv (G32C, 3);
same ("CRC-32C's generator over x + 1: quotient and remainder", [hex(quotient, 8), ' ', jn(rest)], 'F5B4253F 0');
require ('that quotient is primitive of degree 31', primitive (quotient) && degree (quotient) == 31);
same ("order of x modulo CRC-32's generator", order (G32, 2 ^ 32 - 1), '4294967295');
same ("order of x modulo CRC-32C's generator", order (G32C, 2 ^ 31 - 1), '2147483647');
names = {'0x07', '0x2F', '0x31', '0x8005', '0x1021', '0x0B, degree 5,'};
gens = [hex2dec('107'), hex2dec('12F'), hex2dec('131'), hex2dec('18005'), hex2dec('11021'), hex2dec('2B')];
for i = 1:6
  [q, rest] = polydiv (gens(i), 3);
  require ([names{i}, ' is x + 1 times a primitive polynomial'], rest == 0 && primitive (q));
end
require ('0x1D and 0x05, of degrees 8 and 5, are primitive', primitive (285) && primitive (37));
few = @(g) arrayfun (@(w) words_of_weight (g, 72, w), 2:4);
same ('0x1D, 64 data bits: words of weight 2, 3 and 4', few (285), '0 274 3997');
same ('0x07, 64 data bits: words of weight 2, 3 and 4', few (263), '0 0 8224');
same ('0x2F, 64 data bits: words of weight 2, 3 and 4', few (303), '0 0 8210');
same ('patterns of three and of four errors in 72 bits', [nchoosek(72, 3), nchoosek(72, 4)], '59640 1028790');
same ('0x1D: one pattern of four errors in so many', sprintf ('%.0f', nchoosek (72, 4) / 3997), '257');
same ('0x07: one pattern of four errors in so many', sprintf ('%.0f', nchoosek (72, 4) / 8224), '125');

section ("Koopman's notation");
rows = {'CRC-32', CRC32, '82608EDB EDB88320'; 'CRC-32C', CRC32C, '8F6E37A0 82F63B78'; ...
        '0x2F', AUTOSAR, '97 F4'; '0x07', SMBUS, '83 E0'; '0x1D', J1850, '8E B8'; '0x31', MAXIM, '98 8C'; ...
        '0x8005', ARC, 'C002 A001'; '0x1021', XMODEM, '8810 8408'; '0x05 of width 5', USB5, '12 14'};
for i = 1:size (rows, 1)
  c = rows{i, 2};
  digits = ceil (c.width / 4);
  same ([rows{i, 1}, ": Koopman's hex and the reflected hex"], [hex(koopman (c.g), digits), ' ', hex(reflect (c.poly, c.width), digits)], rows{i, 3});
end

section ('Hamming distance against length');
lists ('CRC-32', G32, [100000, 4000, 400, 300, 200], 2 ^ 32 - 1, '4294967263 91607 2974 268 171 91');
lists ('CRC-32C', G32C, [1000, 6000, 400, 300, 240], 2 ^ 31 - 1, '2147483615 2147483615 5243 5243 177 177');
lists ('0xBA0DC66B', K61, [1000, 17000, 400, 300, 200], order_by_steps (K61), '114663 114663 16360 16360 152 152');
rows = {'CRC-5-USB', '25', '26'; 'CRC-5 0x0B', '2B', '10 10'; 'CRC-8 0x07', '107', '119 119'; ...
        'CRC-8 0x1D', '11D', '247 13 6'; 'CRC-8 0x2F', '12F', '119 119 3 3'; 'CRC-8 0x31', '131', '119 119'; ...
        'CRC-8 0xD5', '1D5', '85 85 2 2'; 'CRC-16 0x8005', '18005', '32751 32751'; 'CRC-16 0x1021', '11021', '32751 32751'};
for i = 1:size (rows, 1)
  same ([rows{i, 1}, ': longest data words for HD 3, 4, 5, ...'], full_profile (hex2dec (rows{i, 2})), rows{i, 3});
end
same ('order of x modulo the generator 0xBA0DC66B', order_by_steps (K61), '114695');
s = syndromes (303, 12);
same ('x^8, x^9, x^10 and x^11 modulo 0x12F', strjoin (cellstr (dec2bin (s(9:12), 8)).', ' '), '00101111 01011110 10111100 01010111');
c = nchoosek (1:11, 3);
found = c(sums (s(2:end), 3) == 1, :);
same ('the only word of weight four and length 12 with an error at 0', found.', '3 9 11');
same (sprintf ('CRC-32: words of weight four with %d data bits', MTU), weight_four_words (G32, MTU + 32), '223059');
same (sprintf ('CRC-32C: words of weight four with %d data bits', MTU), weight_four_words (G32C, MTU + 32), '312496');
n = MTU + 32;
four = n * (n - 1) / 2 * (n - 2) / 3 * (n - 3) / 4;
same ('patterns of four errors in that frame', sprintf ('%.3e', four), '9.058e+14');
same ('one in so many escapes CRC-32, and CRC-32C', sprintf ('%.2e %.2e', four / 223059, four / 312496), '4.06e+09 2.90e+09');
same ('undetected four-bit errors at bit error rate 1e-6, CRC-32', sprintf ('%.2e', 223059 * 1e-24), '2.23e-19');

section ('Bit order, initial value and final XOR');
bits = '10100001000' - '0';
tail = check_bits (USB5, finish (USB5, register (USB5, bits)));
same ('CRC-5-USB of 10100001000: register, then the bits sent', [dec2bin(register (USB5, bits), 5), ' ', char(tail + '0')], '11001 00110');
same ('the register after the whole frame', dec2bin (register (USB5, [bits, tail]), 5), '01100');
lead = [0, TEXT];
tail = zeros (1, 8);
pair = @(a, b, d) [hex(a, d), ' ', hex(b, d)];
after = @(c) pair (register (c, frame_of (c, TEXT)), register (c, [frame_of(c, TEXT), tail]), ceil (c.width / 4));
front = @(c) pair (value (c, TEXT), value (c, lead), ceil (c.width / 4));
same ('0x07 with no init or XOR: check value, zero byte in front', front (SMBUS), 'F4 F4');
same ('0x07: register after the frame, and after a zero byte behind', after (SMBUS), '00 00');
same ('CRC-16/MODBUS: check value, and with a zero byte in front', front (MODBUS), '4B37 BC4D');
same ('CRC-16/MODBUS: register after the frame, and a zero byte behind', after (MODBUS), '0000 0000');
same ('CRC-32: check value, and with a zero byte in front', front (CRC32), 'CBF43926 CE7745FE');
same ('CRC-32: register after the frame, and a zero byte behind', after (CRC32), 'C704DD7B 4710BB9C');
same ("x^32 times thirty-two ones, modulo CRC-32's generator", hex (mulmod (ONES, powmod (32, G32), G32), 8), 'C704DD7B');
plain = crc (32, P32, 0, true, true, ONES);
same ('CRC-32 with init 0 of the text with four bytes inverted', hex (value (plain, [255 - TEXT(1:4), TEXT(5:end)]), 8), 'CBF43926');
same ('fewest zeros in front that escape: 0x1D, 0x2F, CRC-5-USB', [fewest(J1850), fewest(AUTOSAR), fewest(USB5)], '255 127 31');

section ('CRC-32 and CRC-32C');
require ('CRC-32 of 123456789 is the catalogue value', value (CRC32, TEXT) == hex2dec ('CBF43926'));
v = hex2dec ('CE');
steps = {};
for i = 1:8
  v = table_step (hex2dec ('EDB88320'), v);
  steps{i} = hex (v, 8);
end
same ('table entry CE of CRC-32, shifts 1 to 4', strjoin (steps(1:4), ' '), '00000067 EDB88313 9B64C2A9 A00AE274');
same ('table entry CE of CRC-32, shifts 5 to 8', strjoin (steps(5:8), ' '), '5005713A 2802B89D F9B9DF6E 7CDCEFB7');
stated = {'CE 7C231048', '7A B0ACBB32', '01 77B79C2D', '19 641C1F5C', '69 340AC5E3', 'D5 F68D2C9E', 'A9 AFFC9660', '58 651F2550', '69 340BC6D9'; ...
          'CE 6F0A661C', '2E 8CAA3B9F', 'AC EF84D04D', '79 09C50B11', '24 E72EDCCA', 'FC BECA8E79', '4E EDBD6815', '2D 9F787F65', '5C 1CF96D7C'};
names = {'CRC-32', 'CRC-32C'};
both = {CRC32, CRC32C};
for k = 1:2
  t = byte_steps (both{k}, TEXT);
  for i = 1:9
    same (sprintf ('%s after byte %02X: table index and register', names{k}, TEXT(i)), [hex(t(i, 1), 2), ' ', hex(t(i, 2), 8)], stated{k, i});
  end
end
same ('check values of CRC-32 and CRC-32C', pair (value (CRC32, TEXT), value (CRC32C, TEXT), 8), 'CBF43926 E3069283');
same ('residues of CRC-32 and CRC-32C, reflected', pair (residue (CRC32, TEXT), residue (CRC32C, TEXT), 8), 'DEBB20E3 B798B438');
same ('CRC-32C of thirty-two zero bytes', hex (value (CRC32C, zeros (1, 32)), 8), '8A9136AA');
same ('0x04C11DB7 unreflected: with the final XOR, and without', pair (value (BZIP2, TEXT), value (MPEG2, TEXT), 8), 'FC891918 0376E6E7');

section ('Short CRCs');
rows = {'CRC-5/USB', USB5, '19'; 'CRC-8/SMBUS', SMBUS, 'F4'; 'CRC-8/I-432-1', I432, 'A1'; 'CRC-8/SAE-J1850', J1850, '4B'; ...
        'CRC-8/AUTOSAR', AUTOSAR, 'DF'; 'CRC-8/MAXIM-DOW', MAXIM, 'A1'; 'CRC-16/USB', USB16, 'B4C8'; 'CRC-16/MODBUS', MODBUS, '4B37'; ...
        'CRC-16/ARC', ARC, 'BB3D'; 'CRC-16/IBM-SDLC', X25, '906E'; 'CRC-16/XMODEM', XMODEM, '31C3'; 'CRC-16/IBM-3740', IBM3740, '29B1'};
for i = 1:size (rows, 1)
  c = rows{i, 2};
  same ([rows{i, 1}, ': check value'], hex (value (c, TEXT), ceil (c.width / 4)), rows{i, 3});
end
same ('residues of CRC-5/USB, CRC-16/USB and CRC-16/IBM-SDLC', [hex(residue (USB5, TEXT), 2), ' ', hex(residue (USB16, TEXT), 4), ' ', hex(residue (X25, TEXT), 4)], '06 B001 F0B8');

section ('Worked examples and exercises');
[a, rest1] = polydiv (hex2dec ('1D5'), 3);
[b, rest2] = polydiv (a, 7);
same ('0x1D5 over x + 1, then over x^2 + x + 1', [dec2bin(b, 6), ' ', jn([rest1, rest2])], '111101 0 0');
require ('x^5 + x^4 + x^3 + x^2 + 1 is primitive', primitive (b));
same ('order of x modulo 0x1D5', order_by_steps (hex2dec ('1D5')), '93');
same ('order of x modulo (x + 1)^2 (x^14 + x^5 + x^3 + x + 1)', order_by_steps (hex2dec ('14087')), '32766');
g = 2 * hex2dec ('9B') + 1;
same ("0x9B in Koopman's hex: the usual hex, and the lengths", [hex(mod (g, 256), 2), ' ', jn(full_profile (g))], '37 118 118 4 4');
same ('CRC-8/SMBUS of the one byte 31', hex (value (SMBUS, hex2dec ('31')), 2), '97');
same ('CRC-8/I-432-1: register after a good frame', hex (residue (I432, TEXT), 2), 'AC');
same ('shortest frame with an undetected four-bit error, CRC-32', shortest (G32, 4, 4000), '3007');
same ('words of weight four, 2974 and 2975 data bits', [weight_four_words(G32, 3006), weight_four_words(G32, 3007)], '0 1');

printf ('\nAll chapter 51 numbers reproduced.\n');
