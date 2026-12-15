% Reproduce every number in chapter 43 of Error Correction Coding,
% "GF Arithmetic in Software and ISAs", in GNU Octave.
%
% Run it from the repository root:
%
%     octave --no-window-system --norc --quiet octave/ch43_gf_arithmetic_in_software_and_isas.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge
% packages. It is the Octave twin of
% python/ch43_gf_arithmetic_in_software_and_isas.py and prints the same
% lines, which tools/compare-routes.sh checks.
%
% Each check prints the value computed here beside the value the chapter
% states, and the program stops with exit status 1 at the first pair that
% disagrees. A field element is a whole number whose bit k is the coefficient
% of x^k: the RAID field is reduced by x^8 + x^4 + x^3 + x^2 + 1 (0x11D), the
% AES field by x^8 + x^4 + x^3 + x + 1 (0x11B). Values wider than a double
% holds exactly, the 64-bit and 128-bit operands of PCLMULQDQ, Zbc and GHASH,
% are held as row vectors of binary digits with bit 0 first, and their
% carry-less products are a convolution taken modulo 2. The instructions are
% modelled from their published semantics only. The exhaustive checks over all
% 65536 pairs run on whole arrays at once, through multiplication tables built
% from the shift-and-add product, so nothing here is sampled.

1;


% Constants -------------------------------------------------------------------

function v = P_RAID ()
  v = 285;   % 0x11D, x^8 + x^4 + x^3 + x^2 + 1
end

function v = P_AES ()
  v = 283;   % 0x11B, x^8 + x^4 + x^3 + x + 1
end

function b = G128 ()
  b = zeros (1, 129);              % x^128 + x^7 + x^2 + x + 1
  b([1 2 3 8 129]) = 1;
end

function v = DATA ()
  v = hex2dec ({'53', 'CA', '8E', '35'})';
end

function v = BUFFER ()
  v = hex2dec ({'53', 'CA', '8E', '35', 'B7', '5E', 'A0', 'F3', ...
                '9C', '4B', '00', '01', '02', '80', 'FF', '7F'})';
end

% The PCLMULQDQ test vectors of Gueron and Kounavis, and their GCM test vector.
function s = XMM1 ()
  s = '7b5b54657374566563746f725d53475d';
end

function s = XMM2 ()
  s = '48692853686179295b477565726f6e5d';
end

function s = GCM_A ()
  s = '952b2a56a5604ac0b32b6656a05b40b6';
end

function s = GCM_B ()
  s = 'dfa6bf4ded81db03ffcaff95f830f061';
end


% Printing --------------------------------------------------------------------

function v = hd (s)
  v = hex2dec (s);
end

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


% Small polynomials over GF(2) as whole numbers --------------------------------

function d = deg (a)
  if (a == 0)
    d = -1;
  else
    d = numel (dec2bin (a)) - 1;
  end
end

% The carry-less product, on whole arrays: the shifted copies of a picked by
% the bits of b, added by XOR.
function r = clmul (a, b)
  r = zeros (size (a .* b));
  i = 0;
  while (any (b(:) >= 2^i))
    r = bitxor (r, (a * 2^i) .* bitand (floor (b / 2^i), 1));
    i = i + 1;
  end
end

function [q, a] = polydivmod (a, p)
  q = 0;
  d = deg (p);
  while (a > 0 && deg (a) >= d)
    s = deg (a) - d;
    q = q + 2^s;
    a = bitxor (a, p * 2^s);
  end
end

% The remainder modulo p, on whole arrays.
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

function r = rev8 (v)
  r = zeros (size (v));
  for i = 0:7
    r = r + bitand (floor (v / 2^i), 1) * 2^(7 - i);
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

% ex(k + 1) is g^k for k = 0..254, and lg(a + 1) the exponent of a nonzero a.
% lg(1), the log of zero, is -1 and stands for no value.
function [ex, lg] = log_tables (p, g)
  ex = zeros (1, 255);
  lg = -ones (1, 256);
  x = 1;
  for k = 0:254
    ex(k + 1) = x;
    lg(x + 1) = k;
    x = mulmod (x, g, p);
  end
end

% The inverse by Fermat's theorem, a^254, on whole arrays, with 0 mapped to 0.
function r = gfinv (a, p)
  r = ones (size (a));
  base = a;
  e = 254;
  while (e > 0)
    if (mod (e, 2) == 1)
      r = mulmod (r, base, p);
    end
    base = mulmod (base, base, p);
    e = floor (e / 2);
  end
  r(a == 0) = 0;
end

% T(a + 1, b + 1) is a times b modulo p, by shift and add, for every pair.
function T = multable (p)
  [B, A] = meshgrid (0:255);
  T = mulmod (A, B, p);
end


% Wide polynomials as vectors of binary digits, bit 0 first ---------------------

function b = hexbits (s, n)
  b = zeros (1, n);
  s = fliplr (s);
  for k = 1:numel (s)
    b(4 * k - 3:4 * k) = bitget (hex2dec (s(k)), 1:4);
  end
end

function d = bdeg (b)
  k = find (b, 1, 'last');
  if (isempty (k))
    d = -1;
  else
    d = k - 1;
  end
end

function b = bpad (b, n)
  if (numel (b) < n)
    b = [b, zeros(1, n - numel (b))];
  else
    b = b(1:n);
  end
end

function c = bxor (a, b)
  n = max (numel (a), numel (b));
  c = double (xor (bpad (a, n), bpad (b, n)));
end

function c = bclmul (a, b)
  c = mod (conv (a, b), 2);
end

function b = shl (b, k)
  b = [zeros(1, k), b(1:end - k)];
end

function b = shr (b, k)
  b = [b(k + 1:end), zeros(1, k)];
end

function s = bitshex (b, ndig)
  ndig = max (ndig, ceil ((bdeg (b) + 1) / 4));
  b = bpad (b, 4 * ndig);
  s = blanks (ndig);
  for k = 1:ndig
    s(ndig - k + 1) = lower (dec2hex (b(4 * k - 3:4 * k) * [1; 2; 4; 8]));
  end
end

function s = h128 (b)
  s = bitshex (b, 32);
end

function s = h64 (b)
  s = bitshex (b, 16);
end

function [q, a] = bdivmod (a, p)
  dp = bdeg (p);
  p = p(1:dp + 1);
  q = zeros (1, max (numel (a) - dp, 1));
  for k = numel (a) - 1:-1:dp
    if (a(k + 1))
      a(k - dp + 1:k + 1) = double (xor (a(k - dp + 1:k + 1), p));
      q(k - dp + 1) = 1;
    end
  end
  a = bpad (a, dp);
end

function r = bmod (a, p)
  [~, r] = bdivmod (a, p);
end

% Bit 0 of imm8 picks the quadword of src1 and bit 4 that of src2.
function r = pclmulqdq (src1, src2, imm8)
  if (bitand (imm8, 1))
    a = src1(65:128);
  else
    a = src1(1:64);
  end
  if (bitand (imm8, 16))
    b = src2(65:128);
  else
    b = src2(1:64);
  end
  r = bpad (bclmul (a, b), 128);
end

% The RISC-V bitmanip pseudocode for clmulh and clmulr on XLEN-bit vectors.
function out = zbc_clmulh_bits (a, b, xlen)
  out = zeros (1, xlen);
  for i = 1:xlen - 1
    if (b(i + 1))
      out = bxor (out, shr (a, xlen - i));
    end
  end
end

function out = zbc_clmulr_bits (a, b, xlen)
  out = zeros (1, xlen);
  for i = 0:xlen - 1
    if (b(i + 1))
      out = bxor (out, shr (a, xlen - i - 1));
    end
  end
end

% The same instructions on whole arrays of XLEN = 8 operands.
function out = zbc_clmulh8 (a, b)
  out = zeros (size (a .* b));
  for i = 1:7
    out = bitxor (out, floor (a / 2^(8 - i)) .* bitand (floor (b / 2^i), 1));
  end
end

function out = zbc_clmulr8 (a, b)
  out = zeros (size (a .* b));
  for i = 0:7
    out = bitxor (out, floor (a / 2^(7 - i)) .* bitand (floor (b / 2^i), 1));
  end
end

% Algorithm 1 of NIST SP 800-38D: bits are numbered from the left, and
% R = 11100001 || 0^120. With bit 0 first, bit i from the left of a block is
% element 128 - i of its vector.
function z = ghash_mul (x, y)
  R = zeros (1, 128);
  R([121 126 127 128]) = 1;
  z = zeros (1, 128);
  v = y;
  for i = 0:127
    if (x(128 - i))
      z = bxor (z, v);
    end
    if (v(1))
      v = bxor (shr (v, 1), R);
    else
      v = shr (v, 1);
    end
  end
end

% Algorithm 4 of the white paper: reduce [X3:X2:X1:X0] by shifts and XORs.
function r = algorithm4 (v)
  v = bpad (v, 256);
  x0 = v(1:64);
  x1 = v(65:128);
  x2 = v(129:192);
  x3 = v(193:256);
  d = bxor (bxor (bxor (x2, shr (x3, 63)), shr (x3, 62)), shr (x3, 57));
  hdv = [d, x3];
  h = bxor (bxor (bxor (hdv, shl (hdv, 1)), shl (hdv, 2)), shl (hdv, 7));
  r = bxor ([x0, x1], h);
end

function k = fold_count (n, d)
  top = 2 * n - 2;
  k = 0;
  while (top >= n)
    top = max (n - 1, top - n + d);
    k = k + 1;
  end
end

function s = fold_ladder (n, d)
  top = 2 * n - 2;
  out = top;
  while (top >= n)
    top = max (n - 1, top - n + d);
    out(end + 1) = top;
  end
  s = jn (out);
end


% Byte shuffles and bit matrices --------------------------------------------------

function out = pshufb (table, index)
  out = zeros (size (index));
  for k = 1:numel (index)
    if (bitand (index(k), 128) == 0)
      out(k) = table(bitand (index(k), 15) + 1);
    end
  end
end

function out = tbl (table, index)
  out = zeros (size (index));
  for k = 1:numel (index)
    if (index(k) < 16)
      out(k) = table(index(k) + 1);
    end
  end
end

% PSRAW by 4 on the 16-bit words of a byte buffer, little-endian.
function out = psraw4 (buf)
  out = zeros (1, numel (buf));
  for k = 1:2:numel (buf)
    w = buf(k) + 256 * buf(k + 1);
    if (w >= 32768)
      w = w - 65536;
    end
    r = mod (floor (w / 16), 65536);
    out(k) = mod (r, 256);
    out(k + 1) = floor (r / 256);
  end
end

% A quadword for GF2P8AFFINEQB is held as its eight row bytes: rows(i + 1) is
% row i of the matrix, which the instruction reads from byte 7 - i.
function rows = qword_from_columns (cols)
  rows = zeros (1, 8);
  for j = 0:7
    for i = 0:7
      if (bitand (floor (cols(j + 1) / 2^i), 1))
        rows(i + 1) = rows(i + 1) + 2^j;
      end
    end
  end
end

function s = qw (rows)
  s = ['0x' sprintf('%02X', rows)];
end

% GF2P8AFFINEQB on whole arrays of bytes: bit i is the parity of row i AND x,
% XOR bit i of b.
function r = affine (x, rows, b)
  r = zeros (size (x));
  for i = 0:7
    t = bitand (rows(i + 1), x);
    par = zeros (size (x));
    for k = 0:7
      par = bitxor (par, bitand (floor (t / 2^k), 1));
    end
    r = r + par * 2^i;
  end
  r = bitxor (r, b);
end

function r = aes_affine (v)
  r = 0;
  for i = 0:7
    bit = 0;
    for k = [0 4 5 6 7]
      bit = bitxor (bit, bitand (floor (v / 2^mod (i + k, 8)), 1));
    end
    r = r + bit * 2^i;
  end
end

function s = bits_of (v)
  s = jn (find (bitget (v, 1:8)) - 1);
end

function r = tower_mul (u, w, M16)
  u1 = floor (u / 16);
  u0 = mod (u, 16);
  w1 = floor (w / 16);
  w0 = mod (w, 16);
  m = @(a, b) M16(sub2ind ([16 16], a + 1, b + 1));
  hi = bitxor (bitxor (m (u1, w1), m (u1, w0)), m (u0, w1));
  lo = bitxor (m (m (u1, w1), 9 * ones (size (u1))), m (u0, w0));
  r = hi * 16 + lo;
end


% Log and antilog tables ----------------------------------------------------------

function check_log_tables (MR)
  section ('Log and antilog tables in the RAID field 0x11D, generator 0x02');
  [ex, lg] = log_tables (P_RAID (), 2);
  L = @(a) lg(hd (a) + 1);
  same ('order of 0x02 in the RAID field', num (order (2, P_RAID ())), '255');
  same ('log of 0x53', num (L ('53')), '206');
  same ('log of 0xCA', num (L ('CA')), '73');
  same ('log 0x53 + log 0xCA', num (L ('53') + L ('CA')), '279');
  same ('279 reduced modulo 255', num (mod (279, 255)), '24');
  same ('antilog of 24', hx (ex(24 + 1)), '0x8F');
  same ('0x53 x 0xCA by shift and add', hx (mulmod (hd ('53'), hd ('CA'), P_RAID ())), '0x8F');
  same ('log of 0x8E', num (L ('8E')), '254');
  same ('log of 0x35', num (L ('35')), '39');
  same ('log 0x8E + log 0x35', num (L ('8E') + L ('35')), '293');
  same ('0x8E x 0x35 through the logs', hx (ex(mod (293, 255) + 1)), '0x94');
  same ('0x8E x 0x35 by shift and add', hx (mulmod (hd ('8E'), hd ('35'), P_RAID ())), '0x94');
  same ('293 reduced modulo 255', num (mod (293, 255)), '38');
  same ('antilog of 38', hx (ex(38 + 1)), '0x94');
  same ('log of 0x94', num (L ('94')), '38');
  same ('log 0x94 - log 0x35 + 255', num (L ('94') - L ('35') + 255), '254');
  same ('0x94 / 0x35', hx (ex(mod (L ('94') - L ('35') + 255, 255) + 1)), '0x8E');
  same ('log 0x8F - log 0xCA + 255', num (L ('8F') - L ('CA') + 255), '206');
  same ('0x8F / 0xCA', hx (ex(206 + 1)), '0x53');
  same ('255 - log 0x53', num (255 - L ('53')), '49');
  same ('inverse of 0x53 in the RAID field', hx (ex(49 + 1)), '0x8C');
  same ('inverse of 0x53 by Fermat', hx (gfinv (hd ('53'), P_RAID ())), '0x8C');
  same ('log of 0xB7', num (L ('B7')), '158');
  same ('log of 0x5E', num (L ('5E')), '70');
  same ('log 0xB7 + log 0x5E', num (L ('B7') + L ('5E')), '228');
  same ('0xB7 x 0x5E', hx (mulmod (hd ('B7'), hd ('5E'), P_RAID ())), '0x3D');
  same ('antilog of 158 + 70', hx (ex(158 + 70 + 1)), '0x3D');

  ex2 = ex(mod (0:509, 255) + 1);
  same ('largest sum of two logs', num (2 * max (lg)), '508');
  same ('entries in the doubled antilog table', num (numel (ex2)), '510');
  same ('doubled antilog table at 279', hx (ex2(279 + 1)), '0x8F');
  same ('bytes in the log table', num (numel (lg)), '256');
  same ('bytes in the log and doubled antilog tables', num (numel (lg) + numel (ex2)), '766');
  same ('bytes in the full product table', num (256 * 256), '65536');

  [B, A] = meshgrid (0:255);
  lz = max (lg, 0);
  bylogs = ex2(lz(A + 1) + lz(B + 1) + 1) .* (A > 0 & B > 0);
  require ('log-table product equals shift and add, all 65,536 pairs', isequal (bylogs, MR));

  logz = [510, lg(2:256)];
  expz = [ex2, zeros(1, 511)];
  same ('entries in the antilog table with zero sentinel', num (numel (expz)), '1021');
  require ('sentinel tables multiply with no zero test, all pairs', ...
           isequal (expz(logz(A + 1) + logz(B + 1) + 1), MR));

  section ('The AES field 0x11B, where 0x02 is not a generator');
  same ('order of 0x02 in the AES field', num (order (2, P_AES ())), '51');
  same ('order of 0x03 in the AES field', num (order (3, P_AES ())), '255');
  [~, l3] = log_tables (P_AES (), 3);
  same ('log base 0x03 of 0x53', num (l3(hd ('53') + 1)), '48');
  same ('log base 0x03 of 0xCA', num (l3(hd ('CA') + 1)), '207');
  same ('sum of the two logs', num (l3(hd ('53') + 1) + l3(hd ('CA') + 1)), '255');
  same ('0x53 x 0xCA in the AES field', hx (mulmod (hd ('53'), hd ('CA'), P_AES ())), '0x01');
  same ('0x57 x 0x83 in the AES field', hx (mulmod (hd ('57'), hd ('83'), P_AES ())), '0xC1');
end


% Split tables and byte shuffles ---------------------------------------------------

function check_split_tables (MR)
  section ('Split tables: a constant times a byte from two 16-entry tables');
  c = hd ('53');
  lo = MR(c + 1, (0:15) + 1);
  hi = MR(c + 1, (0:15) * 16 + 1);
  same ('low table for 0x53', row (lo), '00 53 A6 F5 51 02 F7 A4 A2 F1 04 57 F3 A0 55 06');
  same ('high table for 0x53', row (hi), '00 59 B2 EB 79 20 CB 92 F2 AB 40 19 8B D2 39 60');
  same ('0xCA as its high and low nibble parts', [hx(bitand (hd ('CA'), 240)) ' ' hx(bitand (hd ('CA'), 15))], ...
        '0xC0 0x0A');
  same ('0x53 x 0x0A', hx (mulmod (c, 10, P_RAID ())), '0x04');
  same ('0x53 x 0xC0', hx (mulmod (c, hd ('C0'), P_RAID ())), '0x8B');
  same ('low table at 0xA', hx (lo(10 + 1)), '0x04');
  same ('high table at 0xC', hx (hi(12 + 1)), '0x8B');
  same ('0x04 XOR 0x8B', hx (bitxor (lo(10 + 1), hi(12 + 1))), '0x8F');
  [V, C] = meshgrid (0:255);
  split = bitxor (MR(sub2ind ([256 256], C + 1, bitand (V, 15) + 1)), ...
                  MR(sub2ind ([256 256], C + 1, floor (V / 16) * 16 + 1)));
  require ('split tables equal shift and add, every constant and byte', isequal (split, MR));
  same ('bytes in one 256-entry table for a constant', num (256), '256');
  same ('bytes in the two split tables', num (numel (lo) + numel (hi)), '32');
  same ('bytes in the eight 16-entry tables for w = 16', num (4 * 2 * 16), '128');
  same ('bytes in a full constant table for w = 16', num (2^16 * 2), '131072');
  lo2 = MR(2 + 1, (0:15) + 1);
  hi2 = MR(2 + 1, (0:15) * 16 + 1);
  same ('low table for 0x02 at 0xC', hx (lo2(12 + 1)), '0x18');
  same ('0x02 x 0x90 before reduction', sprintf ('0x%03X', clmul (2, hd ('90'))), '0x120');
  same ('0x120 + 0x11D', hx (bitxor (hd ('120'), P_RAID ())), '0x3D');
  same ('high table for 0x02 at 0x9', hx (hi2(9 + 1)), '0x3D');
  same ('0x02 x 0x9C', hx (bitxor (lo2(12 + 1), hi2(9 + 1))), '0x25');
  same ('0x9C doubled before reduction', sprintf ('0x%03X', hd ('9C') * 2), '0x138');
  same ('0x138 + 0x11D', hx (bitxor (hd ('9C') * 2, P_RAID ())), '0x25');

  section ('Byte shuffles over a 16-byte buffer');
  same ('PSHUFB with index 0x8A', num (pshufb (lo, hd ('8A'))), '0');
  same ('PSHUFB with index 0x0A', hx (pshufb (lo, 10)), '0x04');
  same ('TBL with index 0x1A', num (tbl (lo, hd ('1A'))), '0');
  w = psraw4 (hd ({'53', 'CA'})');
  same ('PSRAW by 4 of the word 0xCA53', sprintf ('0x%04X', w(1) + 256 * w(2)), '0xFCA5');
  w2 = psraw4 (hd ({'35', '8E'})');
  same ('PSRAW by 4 of the word 0x8E35', sprintf ('0x%04X', w2(1) + 256 * w2(2)), '0xF8E3');
  same ('low byte of the shifted word 0xFCA5', hx (w(1)), '0xA5');
  same ('high byte of the shifted word 0xFCA5', hx (w(2)), '0xFC');
  same ('low nibble of 0xA5, the high nibble of 0x53', num (bitand (w(1), 15)), num (floor (hd ('53') / 16)));
  same ('low nibble of 0xFC, the high nibble of 0xCA', num (bitand (w(2), 15)), num (floor (hd ('CA') / 16)));
  same ('0xF8E3 bytes AND 0x0F', [hx(bitand (w2(1), 15)) ' ' hx(bitand (w2(2), 15))], '0x03 0x08');
  buf = BUFFER ();
  shifted = psraw4 (buf);
  high_nibbles = bitand (shifted, 15);
  low_nibbles = bitand (buf, 15);
  require ('PSRAW then AND 0x0F gives every high nibble', isequal (high_nibbles, floor (buf / 16)));
  product = bitxor (pshufb (lo, low_nibbles), pshufb (hi, high_nibbles));
  require ('two PSHUFB and a PXOR multiply all 16 bytes by 0x53', ...
           isequal (product, mulmod (c * ones (size (buf)), buf, P_RAID ())));
  require ('TBL gives the same 16 products', ...
           isequal (bitxor (tbl (lo, low_nibbles), tbl (hi, floor (buf / 16))), product));
  same ('0x53 times the bytes 53 CA 8E 35', row (product(1:4)), 'D5 8F A7 E9');

  section ('Multiplying four packed bytes by 0x02 with a mask');
  d = DATA ();
  v = d(1) + d(2) * 2^8 + d(3) * 2^16 + d(4) * 2^24;
  top = bitand (v, hd ('80808080'));
  mask = mod (top * 2 - floor (top / 128), 2^32);
  vv = bitxor (bitand (v * 2, hd ('FEFEFEFE')), bitand (mask, hd ('1D1D1D1D')));
  same ('the word holding 53 CA 8E 35', sprintf ('0x%08X', v), '0x358ECA53');
  same ('v AND 0x80808080', sprintf ('0x%08X', top), '0x00808000');
  same ('t << 1', sprintf ('0x%08X', top * 2), '0x01010000');
  same ('t >> 7', sprintf ('0x%08X', floor (top / 128)), '0x00010100');
  same ('MASK(v)', sprintf ('0x%08X', mask), '0x00FFFF00');
  same ('MASK(v) AND 0x1D1D1D1D', sprintf ('0x%08X', bitand (mask, hd ('1D1D1D1D'))), '0x001D1D00');
  same ('(v << 1) AND 0xFEFEFEFE', sprintf ('0x%08X', bitand (v * 2, hd ('FEFEFEFE'))), '0x6A1C94A6');
  same ('0x02 times the four bytes', sprintf ('0x%08X', vv), '0x6A0189A6');
  [B, A] = meshgrid (0:255);
  W = A + 256 * B;
  T = bitand (W, hd ('8080'));
  M = mod (T * 2 - floor (T / 128), 65536);
  got = bitxor (bitand (W * 2, hd ('FEFE')), bitand (M, hd ('1D1D')));
  want = MR(2 + 1, A + 1) + 256 * MR(2 + 1, B + 1);
  require ('the mask method equals shift and add, all 2^16 byte pairs', isequal (got(:), want(:)));
end


% RAID-6 --------------------------------------------------------------------------

function check_raid6 (MR)
  section ('RAID-6 over four data bytes 53 CA 8E 35');
  [ex, ~] = log_tables (P_RAID (), 2);
  m = @(a, b) MR(sub2ind ([256 256], a + 1, b + 1));
  d = DATA ();
  p = 0;
  q = 0;
  terms = zeros (1, 4);
  for i = 0:3
    p = bitxor (p, d(i + 1));
    terms(i + 1) = m (ex(i + 1), d(i + 1));
    q = bitxor (q, terms(i + 1));
  end
  horner = 0;
  for i = 4:-1:1
    horner = bitxor (m (horner, 2), d(i));
  end
  same ('P', hx (p), '0x22');
  same ('the terms g^i D_i', row (terms), '53 89 02 B5');
  same ('Q', hx (q), '0x6D');
  same ('Q by Horner''s rule', hx (horner), '0x6D');

  x = 1;
  y = 3;
  gyx = ex(mod (y - x, 255) + 1);
  den = gfinv (bitxor (gyx, 1), P_RAID ());
  a_ = m (gyx, den);
  gmx = ex(mod (-x, 255) + 1);
  b_ = m (gmx, den);
  pxy = bitxor (d(1), d(3));
  qxy = bitxor (m (ex(1), d(1)), m (ex(3), d(3)));
  dx = bitxor (m (a_, bitxor (p, pxy)), m (b_, bitxor (q, qxy)));
  dy = bitxor (bitxor (p, pxy), dx);
  same ('g^(y - x) for disks 1 and 3', hx (gyx), '0x04');
  same ('g^(y - x) + 1', hx (bitxor (gyx, 1)), '0x05');
  same ('its inverse', hx (den), '0xA7');
  same ('g^(-x)', hx (gmx), '0x8E');
  same ('A', hx (a_), '0xA6');
  same ('B', hx (b_), '0xDD');
  same ('P_xy from the surviving disks', hx (pxy), '0xDD');
  same ('Q_xy from the surviving disks', hx (qxy), '0x51');
  same ('P + P_xy', hx (bitxor (p, pxy)), '0xFF');
  same ('Q + Q_xy', hx (bitxor (q, qxy)), '0x3C');
  same ('A (P + P_xy)', hx (m (a_, bitxor (p, pxy))), '0xCC');
  same ('B (Q + Q_xy)', hx (m (b_, bitxor (q, qxy))), '0x06');
  same ('recovered D_1', hx (dx), '0xCA');
  same ('recovered D_3', hx (dy), '0x35');

  [W, U] = meshgrid (0:255);
  pp = bitxor (bitxor (bitxor (d(1), U), d(3)), W);
  qq = bitxor (bitxor (bitxor (m (ex(1) * ones (size (U)), d(1) * ones (size (U))), m (ex(2) * ones (size (U)), U)), ...
                       m (ex(3) * ones (size (U)), d(3) * ones (size (U)))), m (ex(4) * ones (size (U)), W));
  rx = bitxor (m (a_ * ones (size (U)), bitxor (pp, pxy)), m (b_ * ones (size (U)), bitxor (qq, qxy)));
  ok = (rx == U) & (bitxor (bitxor (pp, pxy), rx) == W);
  require ('A and B recover every one of the 65,536 lost pairs', all (ok(:)));
end


% Carry-less multiplication --------------------------------------------------------

function check_clmul ()
  section ('Carry-less multiplication');
  a = hd ('53');
  b = hd ('CA');
  partials = a * 2.^(find (bitget (b, 1:8)) - 1);
  same ('partial products of 0x53 by 0xCA', ...
        strjoin (arrayfun (@hx, partials, 'UniformOutput', false), ' '), '0xA6 0x298 0x14C0 0x2980');
  c = clmul (a, b);
  same ('their XOR, the carry-less product', hx (c), '0x3F7E');
  same ('their integer sum', hx (sum (partials)), '0x417E');
  same ('0x53 x 0xCA as integers', num (a * b), '16766');
  same ('0x53 and 0xCA in decimal', [num(a) ' ' num(b)], '83 202');
  same ('0x417E in decimal', num (hd ('417E')), '16766');
  same ('degree of 0x3F7E', num (deg (hd ('3F7E'))), '13');
  same ('ones in column 7 of the partial products', num (sum (bitand (floor (partials / 128), 1))), '4');
  dif = bitxor (c, sum (partials));
  same ('0x3F7E XOR 0x417E', sprintf ('0x%04X', dif), '0x7E00');
  same ('lowest bit where the two sums differ', num (find (bitget (dif, 1:16), 1) - 1), '9');
  same ('0x3F7E in 15 bits', dec2bin (hd ('3F7E'), 15), '011111101111110');
  same ('0x417E in 15 bits', dec2bin (hd ('417E'), 15), '100000101111110');
  [B, A] = meshgrid (0:255);
  require ('a product of two bytes fits in 15 bits, all pairs', all (all (clmul (A, B) < 2^15)));

  section ('PCLMULQDQ on the white-paper test vectors');
  x1 = hexbits (XMM1 (), 128);
  x2 = hexbits (XMM2 (), 128);
  same ('xmm1', h128 (x1), '7b5b54657374566563746f725d53475d');
  same ('xmm2', h128 (x2), '48692853686179295b477565726f6e5d');
  same ('imm8 = 0x00, xmm1 low times xmm2 low', h128 (pclmulqdq (x1, x2, 0)), ...
        '1d4d84c85c3440c0929633d5d36f0451');
  same ('imm8 = 0x01, xmm1 high times xmm2 low', h128 (pclmulqdq (x1, x2, 1)), ...
        '1a2bf6db3a30862fbabf262df4b7d5c9');
  same ('imm8 = 0x10, xmm1 low times xmm2 high', h128 (pclmulqdq (x1, x2, 16)), ...
        '1bd17c8d556ab5a17fa540ac2a281315');
  same ('imm8 = 0x11, xmm1 high times xmm2 high', h128 (pclmulqdq (x1, x2, 17)), ...
        '1d1e1f2c592e7c45d66ee03e410fd4ed');
  t5 = zeros (1, 128);
  t5(64) = 1;
  same ('x^63 times x^63', h128 (pclmulqdq (t5, t5, 0)), '40000000000000000000000000000000');
  p00 = pclmulqdq (x1, x2, 0);
  p01 = pclmulqdq (x1, x2, 1);
  p10 = pclmulqdq (x1, x2, 16);
  p11 = pclmulqdq (x1, x2, 17);
  require ('bit 127 of all four products is 0', ~any ([p00(128), p01(128), p10(128), p11(128)]));
  combined = bxor (bxor ([zeros(1, 128), p11], [zeros(1, 64), bxor(p01, p10)]), p00);
  require ('the four products combine into the 256-bit product', ...
           isequal (bpad (combined, 256), bpad (bclmul (x1, x2), 256)));
  mid = bxor (bxor (bclmul (bxor (x1(1:64), x1(65:128)), bxor (x2(1:64), x2(65:128))), p00), p11);
  require ('Karatsuba: a third product gives the middle term', isequal (bpad (mid, 128), bxor (p01, p10)));

  section ('RISC-V Zbc on the two low quadwords, XLEN = 64');
  a = x1(1:64);
  b = x2(1:64);
  full = bpad (bclmul (a, b), 128);
  same ('clmul', h64 (full(1:64)), '929633d5d36f0451');
  same ('clmulh', h64 (zbc_clmulh_bits (a, b, 64)), '1d4d84c85c3440c0');
  same ('clmulr', h64 (zbc_clmulr_bits (a, b, 64)), '3a9b0990b8688181');
  same ('clmulr as bits 126 to 63 of the product', h64 (full(64:127)), '3a9b0990b8688181');
  require ('clmulh and clmul join into the full product, XLEN = 8', ...
           isequal (zbc_clmulh8 (A, B) * 256 + mod (clmul (A, B), 256), clmul (A, B)));
  require ('clmulr is clmul of the reversed operands reversed, XLEN = 8', ...
           isequal (zbc_clmulr8 (A, B), rev8 (mod (clmul (rev8 (A), rev8 (B)), 256))));
end


% Reduction ----------------------------------------------------------------------

function check_reduction ()
  section ('Folding the product 0x3F7E');
  c = clmul (hd ('53'), hd ('CA'));
  cases = {P_RAID(), hd('1D'), {'0x2CB', '0x2B5', '0x3A', '0x8F'}, 'RAID', '0x02 0xB5'; ...
           P_AES(),  hd('1B'), {'0x249', '0x237', '0x36', '0x01'}, 'AES',  '0x02 0x37'};
  for k = 1:2
    [p, tail, stated, name, parts] = cases{k, :};
    h1 = floor (c / 256);
    l1 = mod (c, 256);
    f1 = bitxor (clmul (h1, tail), l1);
    h2 = floor (f1 / 256);
    l2 = mod (f1, 256);
    f2 = bitxor (clmul (h2, tail), l2);
    same (sprintf ('%s: high and low parts of 0x3F7E', name), [hx(h1) ' ' hx(l1)], '0x3F 0x7E');
    same (sprintf ('%s: 0x3F times %s', name, hx (tail)), hx (clmul (h1, tail)), stated{1});
    same (sprintf ('%s: first fold', name), hx (f1), stated{2});
    same (sprintf ('%s: high and low parts of the first fold', name), [hx(h2) ' ' hx(l2)], parts);
    same (sprintf ('%s: 0x02 times %s', name, hx (tail)), hx (clmul (h2, tail)), stated{3});
    same (sprintf ('%s: second fold', name), hx (f2), stated{4});
    same (sprintf ('%s: remainder by long division', name), hx (polymod (c, p)), stated{4});
  end
  same ('folds for degree 8 with a tail of degree 4', num (fold_count (8, 4)), '2');
  same ('folds for degree 64 with a tail of degree 4', num (fold_count (64, 4)), '2');
  same ('folds for degree 128 with a tail of degree 7', num (fold_count (128, 7)), '2');
  same ('folds for degree 16 with a tail of degree 12', num (fold_count (16, 12)), '4');
  ok = true;
  for n = 2:128
    for d = 0:n - 1
      ok = ok && fold_count (n, d) == ceil ((n - 1) / (n - d));
    end
  end
  require ('folds equal ceil((n - 1) / (n - d)) for n from 2 to 128 and every d < n', ok);
  same ('degree bounds, degree 8 with a tail of degree 4', fold_ladder (8, 4), '14 10 7');
  same ('degree bounds, degree 64 with a tail of degree 4', fold_ladder (64, 4), '126 66 63');
  same ('degree bounds, degree 128 with a tail of degree 7', fold_ladder (128, 7), '254 133 127');
  same ('degree bounds, degree 16 with a tail of degree 12', fold_ladder (16, 12), '30 26 22 18 15');

  section ('Barrett reduction of 0x3F7E');
  cases = {P_RAID(), {'0x11C', '0x3DF4', '0x3FF1', '0x8F'}, 'RAID'; ...
           P_AES(),  {'0x11A', '0x3D76', '0x3F7F', '0x01'}, 'AES'};
  for k = 1:2
    [p, stated, name] = cases{k, :};
    mu = polydivmod (2^16, p);
    ch = floor (c / 256);
    t = floor (clmul (ch, mu) / 256);
    [qt, ~] = polydivmod (c, p);
    same (sprintf ('%s: mu = floor(x^16 / g)', name), hx (mu), stated{1});
    same (sprintf ('%s: 0x3F times mu', name), hx (clmul (ch, mu)), stated{2});
    same (sprintf ('%s: quotient estimate t', name), hx (t), '0x3D');
    same (sprintf ('%s: true quotient', name), hx (qt), '0x3D');
    same (sprintf ('%s: t times g', name), hx (clmul (t, p)), stated{3});
    same (sprintf ('%s: remainder', name), hx (bitxor (c, clmul (t, p))), stated{4});
    v = 0:2^15 - 1;
    barrett = bitxor (v, clmul (floor (clmul (floor (v / 256), mu) / 256), p));
    require (sprintf ('%s: Barrett is exact for all 32,768 products', name), isequal (barrett, polymod (v, p)));
  end
  same ('RAID: x^16 mod g', hx (polymod (2^16, P_RAID ())), '0x4C');
  same ('RAID: 0x11C times 0x11D', sprintf ('0x%05X', clmul (hd ('11C'), P_RAID ())), ...
        sprintf ('0x%05X', 2^16 + hd ('4C')));

  section ('Reduction modulo the GCM polynomial');
  g = G128 ();
  x256 = zeros (1, 257);
  x256(257) = 1;
  [q, s] = bdivmod (x256, g);
  require ('floor(x^256 / g) is g itself', isequal (bpad (q, 129), g));
  same ('x^256 mod g', ['0x' upper(bitshex (s, 1))], '0x4015');
  x1 = hexbits (XMM1 (), 128);
  x2 = hexbits (XMM2 (), 128);
  full = bpad (bclmul (x1, x2), 256);
  t87 = bitget (hd ('87'), 1:8);
  f1 = bxor (bclmul (full(129:256), t87), full(1:128));
  f2 = bxor (bclmul (f1(129:end), t87), f1(1:128));
  same ('degree of the product of the two vectors', num (bdeg (full)), '252');
  same ('degree after the first fold', num (bdeg (f1)), '131');
  same ('GFMUL128 of the two vectors, two folds', h128 (f2), '040229a09a5ed12e7e4e10da323506d2');
  same ('GFMUL128 by long division', h128 (bmod (full, g)), '040229a09a5ed12e7e4e10da323506d2');
  same ('right shifts 64 - 1, 64 - 2 and 64 - 7', jn (64 - [1 2 7]), '63 62 57');
  same ('Algorithm 4 on the product of the two vectors', h128 (algorithm4 (full)), ...
        '040229a09a5ed12e7e4e10da323506d2');
  ok = true;
  for k = 0:254
    xk = zeros (1, 256);
    xk(k + 1) = 1;
    ok = ok && isequal (algorithm4 (xk), bpad (bmod (xk, g), 128));
  end
  require ('Algorithm 4 reduces every x^k, k = 0 to 254, so every product', ok);
end


% GHASH ----------------------------------------------------------------------------

function check_ghash ()
  section ('GHASH multiplication in GCM''s reflected bit order');
  ga = hexbits (GCM_A (), 128);
  gb = hexbits (GCM_B (), 128);
  g = G128 ();
  same ('block A', h128 (ga), '952b2a56a5604ac0b32b6656a05b40b6');
  same ('block B', h128 (gb), 'dfa6bf4ded81db03ffcaff95f830f061');
  R = zeros (1, 128);
  R([121 126 127 128]) = 1;
  same ('R as a 128-bit block', char ('0' + fliplr (R)), ['11100001' repmat('0', 1, 120)]);
  same ('the first byte of R reversed, the tail of g', hx (R(121:128) * 2.^(7:-1:0)'), ...
        hx (g(1:8) * 2.^(0:7)'));
  same ('the tail of g', 'x^0 x^1 x^2 x^7', ...
        strjoin (arrayfun (@(k) sprintf ('x^%d', k), find (bitget (hd ('87'), 1:8)) - 1, ...
                           'UniformOutput', false), ' '));
  ra = fliplr (ga);
  rb = fliplr (gb);
  same ('Reflect(A)', h128 (ra), '6d02da056a66d4cd035206a56a54d4a9');
  same ('Reflect(B)', h128 (rb), '860f0c1fa9ff53ffc0db81b7b2fd65fb');
  c = bmod (bclmul (ra, rb), g);
  same ('C = Reflect(A) Reflect(B) mod g', h128 (c), '065b7fc3340123f26ddaa34b50d7ca5b');
  same ('Reflect(C)', h128 (fliplr (bpad (c, 128))), 'da53eb0ad2c55bb64fc4802cc3feda60');
  same ('NIST SP 800-38D Algorithm 1 on A and B', h128 (ghash_mul (ga, gb)), ...
        'da53eb0ad2c55bb64fc4802cc3feda60');
  require ('clmul(A, B) shifted left once is the reflected product', ...
           isequal (shl (bpad (bclmul (ga, gb), 256), 1), fliplr (bpad (bclmul (ra, rb), 256))));
  same ('bytes in sixteen 256-entry tables of 16 bytes', num (16 * 256 * 16), '65536');
  same ('bytes in thirty-two 16-entry tables of 16 bytes', num (32 * 16 * 16), '8192');
end


% GFNI -----------------------------------------------------------------------------

function check_gfni (MR, MA)
  section ('GF2P8MULB and GF2P8AFFINEQB');
  same ('GF2P8MULB 0x57 by 0x83', hx (mulmod (hd ('57'), hd ('83'), P_AES ())), '0xC1');
  same ('GF2P8MULB 0x53 by 0xCA', hx (mulmod (hd ('53'), hd ('CA'), P_AES ())), '0x01');
  same ('byte products in one 512-bit register', num (512 / 8), '64');
  ident = qword_from_columns (2.^(0:7));
  same ('the identity matrix as a quadword', qw (ident), '0x0102040810204080');
  require ('the identity matrix fixes every byte', isequal (affine (0:255, ident, 0), 0:255));

  a_cols = arrayfun (@aes_affine, 2.^(0:7));
  qa = qword_from_columns (a_cols);
  same ('columns of the AES affine matrix', row (a_cols), '1F 3E 7C F8 F1 E3 C7 8F');
  same ('the AES affine matrix as a quadword', qw (qa), '0xF1E3C78F1F3E7CF8');
  same ('row 0, byte 7, of that quadword', hx (qa(1)), '0xF1');
  same ('bits set in 0xF1', bits_of (qa(1)), '0 4 5 6 7');
  hex63 = hd ('63');
  same ('GF2P8AFFINEINVQB of 0x53 with 0x63', hx (affine (gfinv (hd ('53'), P_AES ()), qa, hex63)), '0xED');
  same ('GF2P8AFFINEINVQB of 0x00 with 0x63', hx (affine (gfinv (0, P_AES ()), qa, hex63)), '0x63');
  same ('GF2P8AFFINEINVQB of 0x01 with 0x63', hx (affine (gfinv (1, P_AES ()), qa, hex63)), '0x7C');
  sbox = affine (gfinv (0:255, P_AES ()), qa, hex63);
  require ('the S-box from the instruction is a permutation', numel (unique (sbox)) == 256);

  section ('Moving between the RAID field and the AES field');
  sub = 0;
  for k = 0:8
    if (bitand (floor (P_RAID () / 2^k), 1))
      term = 1;
      for j = 1:k
        term = clmul (term, 3);
      end
      sub = bitxor (sub, term);
    end
  end
  same ('0x11D with x replaced by x + 1', sprintf ('0x%02X', sub), '0x11B');
  t_cols = zeros (1, 8);
  t_cols(1) = 1;
  for j = 2:8
    t_cols(j) = mulmod (t_cols(j - 1), 3, P_AES ());
  end
  qt = qword_from_columns (t_cols);
  same ('powers 0x03^j in the AES field', row (t_cols), '01 03 05 0F 11 33 55 FF');
  same ('the map T as a quadword', qw (qt), '0xFFAACC88F0A0C080');
  tmap = affine (0:255, qt, 0);
  require ('T is its own inverse', isequal (tmap(tmap + 1), 0:255));
  [B, A] = meshgrid (0:255);
  lhs = tmap(MR + 1);
  rhs = MA(sub2ind ([256 256], tmap(A + 1) + 1, tmap(B + 1) + 1));
  require ('T turns RAID products into AES products, all pairs', isequal (lhs, rhs));
  picked = @(v) row (t_cols(find (bitget (v, 1:8))));
  same ('set bits of 0x53', bits_of (hd ('53')), '0 1 4 6');
  same ('columns of T for 0x53', picked (hd ('53')), '01 03 11 55');
  same ('set bits of 0xF7', bits_of (hd ('F7')), '0 1 2 4 5 6 7');
  same ('columns of T for 0xF7', picked (hd ('F7')), '01 03 05 11 33 55 FF');
  same ('set bits of 0xF5', bits_of (hd ('F5')), '0 2 4 5 6 7');
  same ('columns of T for 0xF5', picked (hd ('F5')), '01 05 11 33 55 FF');
  same ('T(0x53)', hx (tmap(hd ('53') + 1)), '0x46');
  same ('T(0xCA)', hx (tmap(hd ('CA') + 1)), '0xA6');
  same ('0x46 x 0xA6 in the AES field', hx (mulmod (hd ('46'), hd ('A6'), P_AES ())), '0xF7');
  same ('T(0xF7), the RAID product 0x53 x 0xCA', hx (tmap(hd ('F7') + 1)), '0x8F');
  same ('inverse of 0x46 in the AES field', hx (gfinv (hd ('46'), P_AES ())), '0xF5');
  same ('T(0xF5), the RAID inverse of 0x53', hx (tmap(hd ('F5') + 1)), '0x8C');

  section ('Multiplying by a constant with one GF2P8AFFINEQB');
  consts = {'02', '0x8001828488102040'; 'A6', '0xAA5501A8FAF5EAD5'; 'DD', '0x57AE0B41D5AA55AB'};
  for k = 1:3
    c = hd (consts{k, 1});
    same (sprintf ('matrix of multiplication by %s in the RAID field', hx (c)), ...
          qw (qword_from_columns (MR(c + 1, 2.^(0:7) + 1))), consts{k, 2});
  end
  same ('columns for 0x02', row (MR(2 + 1, 2.^(0:7) + 1)), '02 04 08 10 20 40 80 1D');
  m2 = qword_from_columns (MR(2 + 1, 2.^(0:7) + 1));
  same ('0x8E through the matrix for 0x02', hx (affine (hd ('8E'), m2, 0)), '0x01');
  ok = true;
  for c = 0:255
    ok = ok && isequal (affine (0:255, qword_from_columns (MR(c + 1, 2.^(0:7) + 1)), 0), MR(c + 1, :));
  end
  require ('the matrix for c gives c x v, every c and v in the RAID field', ok);

  section ('The tower basis change of chapter 42 as a quadword');
  [B16, A16] = meshgrid (0:15);
  M16 = mulmod (A16, B16, 19);
  rho = 1;
  for j = 1:7
    rho(end + 1) = tower_mul (rho(end), hd ('2E'), M16);
  end
  qphi = qword_from_columns (rho);
  same ('powers of rho = 0x2E in the tower', row (rho), '01 2E 49 43 35 D0 3D E9');
  same ('the map phi as a quadword', qw (qphi), '0xDD0A52C670D2ACA0');
  phimap = affine (0:255, qphi, 0);
  same ('phi(0x53)', hx (phimap(hd ('53') + 1)), '0x27');
  require ('phi turns AES products into tower products, all pairs', ...
           isequal (phimap(MA + 1), tower_mul (phimap(A + 1), phimap(B + 1), M16)));
  phinv = zeros (1, 256);
  phinv(phimap + 1) = 0:255;
  qout = qword_from_columns (affine (phinv(2.^(0:7) + 1), qa, 0));
  same ('A phi^-1 as a quadword', qw (qout), '0x658F59057B8ED086');
  same ('A phi^-1 applied to the tower inverse 0xB9', hx (affine (hd ('B9'), qout, 0)), '0x8E');
  same ('the same with the constant 0x63, S(0x53)', hx (affine (hd ('B9'), qout, hex63)), '0xED');
end


% Main -----------------------------------------------------------------------------

MR = multable (P_RAID ());
MA = multable (P_AES ());
check_log_tables (MR);
check_split_tables (MR);
check_raid6 (MR);
check_clmul ();
check_reduction ();
check_ghash ();
check_gfni (MR, MA);
printf ('\nAll chapter 43 numbers reproduced.\n');
