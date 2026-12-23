% Reproduce every number in chapter 53 of Error Correction Coding,
% "Parallel CRC Architectures", in GNU Octave.
%
% Run it from the repository root:
%
%     octave --no-window-system --norc --quiet octave/ch53_parallel_crc_architectures.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge
% packages. It is the Octave twin of python/ch53_parallel_crc_architectures.py
% and prints the same lines, which tools/compare-routes.sh checks.
%
% Each check prints the value computed here beside the value the chapter
% states, and the program stops with exit status 1 at the first pair that
% disagrees. A polynomial of degree 32 or less is a whole number whose bit i is
% the coefficient of x^i, held in a double, which is exact below 2^53. A register
% or a data word is a column of zeros and ones whose entry i + 1 is bit i, since a
% word here reaches 512 bits, and a matrix acts on it by the ordinary product
% taken modulo 2. The reference CRC-32 is a register that takes one bit at a time.
1;

addpath (fullfile (fileparts (mfilename ('fullpath')), 'common'));

function same (label, c, s)
  if (isnumeric (c) || islogical (c))
    c = jn (c);
  end
  if (isnumeric (s))
    s = jn (s);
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

% Each number of v in n binary digits.
function s = word_list (v, n)
  s = strjoin (arrayfun (@(x) dec2bin (x, n), v(:)', 'UniformOutput', false), ' ');
end

function s = hex8 (v)
  s = strtrim (sprintf ('%08X ', v));
end

% Name, width, poly without its top bit, init, reflected, xorout, check value.
function c = catalog ()
  c = {
    'CRC-5/USB', 5, 0x05, 0x1F, true, 0x1F, 0x19;
    'CRC-8/SMBUS', 8, 0x07, 0x00, false, 0x00, 0xF4;
    'CRC-8/I-432-1', 8, 0x07, 0x00, false, 0x55, 0xA1;
    'CRC-8/SAE-J1850', 8, 0x1D, 0xFF, false, 0xFF, 0x4B;
    'CRC-8/AUTOSAR', 8, 0x2F, 0xFF, false, 0xFF, 0xDF;
    'CRC-8/MAXIM-DOW', 8, 0x31, 0x00, true, 0x00, 0xA1;
    'CRC-16/USB', 16, 0x8005, 0xFFFF, true, 0xFFFF, 0xB4C8;
    'CRC-16/MODBUS', 16, 0x8005, 0xFFFF, true, 0x0000, 0x4B37;
    'CRC-16/ARC', 16, 0x8005, 0x0000, true, 0x0000, 0xBB3D;
    'CRC-16/IBM-SDLC', 16, 0x1021, 0xFFFF, true, 0xFFFF, 0x906E;
    'CRC-16/XMODEM', 16, 0x1021, 0x0000, false, 0x0000, 0x31C3;
    'CRC-16/IBM-3740', 16, 0x1021, 0xFFFF, false, 0x0000, 0x29B1;
    'CRC-32', 32, 0x04C11DB7, 0xFFFFFFFF, true, 0xFFFFFFFF, 0xCBF43926;
    'CRC-32C', 32, 0x1EDC6F41, 0xFFFFFFFF, true, 0xFFFFFFFF, 0xE3069283};
  for i = 1:rows (c)
    for j = [2 3 4 6 7]
      c{i,j} = double (c{i,j});
    end
  end
end

function g = crc32_poly ()
  g = 2 ^ 32 + hex2dec ('04C11DB7');
end

% Polynomials over GF(2).

function d = degree (a)
  [~, d] = log2 (a);
  d--;
end

function b = tobits (v, n)
  b = bitget (v, 1:n)';
end

function v = tonum (b)
  v = 2 .^ (0:rows (b) - 1) * b;
end

function v = reflect (v, n)
  v = tonum (flipud (tobits (v, n)));
end

function v = timesx (v, g)
  v = 2 * v;
  if (v >= 2 ^ degree (g))
    v = bitxor (v, g);
  end
end

function out = mulmod (a, b, g)
  out = 0;
  for i = degree (b):-1:0
    out = timesx (out, g);
    if (bitget (b, i + 1))
      out = bitxor (out, a);
    end
  end
end

% x^e mod g for any whole e, with (g + 1)/x as the inverse of x.
function out = xpow (e, g)
  if (e >= 0)
    base = 2;
  else
    base = floor (g / 2);
  end
  out = 1;
  e = abs (e);
  while (e > 0)
    if (mod (e, 2) == 1)
      out = mulmod (out, base, g);
    end
    base = mulmod (base, base, g);
    e = floor (e / 2);
  end
end

% Matrices of zeros and ones, built from their columns.

% The numbers first, first * x, first * x^2, ... mod g.
function v = run_on (first, count, g)
  v = zeros (1, count);
  v(1) = first;
  for j = 2:count
    v(j) = timesx (v(j-1), g);
  end
end

function v = powers (first, count, g)
  v = run_on (xpow (first, g), count, g);
end

function m = matrix (v, r)
  m = zeros (r, numel (v));
  for i = 1:r
    m(i,:) = bitget (v, i);
  end
end

function n = levels (leaves)
  n = 0;
  while (2 ^ n < leaves)
    n++;
  end
end

% The inverse by row reduction, or an empty matrix when there is none.
function inv2 = inverse (m)
  r = rows (m);
  a = [m, eye(r)];
  inv2 = [];
  for c = 1:r
    p = find (a(c:r,c), 1);
    if (isempty (p))
      return;
    end
    a([c, c + p - 1],:) = a([c + p - 1, c],:);
    hit = a(:,c) == 1;
    hit(c) = false;
    a(hit,:) = xor (a(hit,:), a(c,:));
  end
  inv2 = double (a(:,r+1:end));
end

function v = new_basis (width, g)
  v = arrayfun (@(j) xpow (width * j, g), 0:degree (g) - 1);
end

% One clock of a parallel engine.

function s = word_step (s, d, m)
  r = rows (m);
  w = columns_of (m);
  if (w >= r)
    d(w-r+1:w) = xor (d(w-r+1:w), s);
    s = mod (m * d, 2);
  else
    e = xor (d, s(r-w+1:r));
    s = double (xor (mod (m * e, 2), [zeros(w, 1); s(1:r-w)]));
  end
end

function n = columns_of (m)
  n = size (m, 2);
end

function v = run_bits (s, message, g)
  r = degree (g);
  v = zeros (1, numel (message));
  for i = 1:numel (message)
    s = timesx (s, g);
    if (message(i) == '1')
      s = bitxor (s, g - 2 ^ r);
    end
    v(i) = s;
  end
end

% The register after each word, the words given as numbers.
function v = run_words (s, words, width, g)
  r = degree (g);
  m = matrix (powers (r, width, g), r);
  s = tobits (s, r);
  v = zeros (1, numel (words));
  for i = 1:numel (words)
    s = word_step (s, tobits (words(i), width), m);
    v(i) = tonum (s);
  end
end

% The words of a message, one to a column, the first bit on the wire at the foot.
function b = wire (data, width, reflected)
  b = bitget (repmat (data(:)', 8, 1), repmat ((1:8)', 1, numel (data)));
  if (! reflected)
    b = flipud (b);
  end
  b = flipud (reshape (b, width, []));
end

function [data, pad] = fill_out (data, sz)
  pad = mod (-numel (data), sz);
  data = [data, zeros(1, pad)];
end

% Any CRC of the catalog, a word at a time. An incomplete last word is filled
% with zero bytes behind the data, and x^(-8p) removes them.
function out = engine (entry, data, width)
  [r, poly, start, refl, xorout] = entry{2:6};
  g = 2 ^ r + poly;
  if (refl)
    start = reflect (start, r);
  end
  m = matrix (powers (r, width, g), r);
  [data, pad] = fill_out (data, width / 8);
  words = wire (data, width, refl);
  s = tobits (start, r);
  for i = 1:columns_of (words)
    s = word_step (s, words(:,i), m);
  end
  out = mulmod (tonum (s), xpow (-8 * pad, g), g);
  if (refl)
    out = reflect (out, r);
  end
  out = bitxor (out, xorout);
end

% CRC-32 in a right-shifting register, words loaded lowest byte first.
function out = mirrored_engine (data, width)
  g = crc32_poly ();
  m = flipud (fliplr (matrix (powers (32, width, g), 32)));
  [data, pad] = fill_out (data, width / 8);
  words = flipud (wire (data, width, true));
  t = ones (32, 1);
  for i = 1:columns_of (words)
    d = words(:,i);
    n = min (width, 32);
    d(1:n) = xor (d(1:n), t(1:n));
    t = xor (mod (m * d, 2), [t(n+1:32); zeros(n, 1)]);
  end
  out = mulmod (tonum (flipud (t)), xpow (-8 * pad, g), g);
  out = bitxor (reflect (out, 32), 2 ^ 32 - 1);
end

% CRC-32 with the loop of the bit-serial register, in the basis T.
function out = changed_basis_engine (data, width)
  g = crc32_poly ();
  persistent kept = {} built = 0
  if (built != width)
    kept = cell (1, 4);
    [kept{:}] = basis_facts (width, g);
    built = width;
  end
  [t_mat, inv2, ~, v] = kept{:};
  [data, pad] = fill_out (data, width / 8);
  drive = mod (v * wire (data, width, true), 2);
  t = tonum (mod (inv2 * ones (32, 1), 2));
  for i = 1:columns_of (drive)
    t = bitxor (timesx (t, g), tonum (drive(:,i)));
  end
  out = mulmod (tonum (mod (t_mat * tobits (t, 32), 2)), xpow (-8 * pad, g), g);
  out = bitxor (reflect (out, 32), 2 ^ 32 - 1);
end

% CRC-32 at 64 bits per clock with one mistake in it, for messages of eight bytes.
function out = wrong_engine (data, mistake)
  m = flipud (fliplr (matrix (powers (32, 64, crc32_poly ()), 32)));
  if (strcmp (mistake, 'columns'))
    m = fliplr (m);
  end
  if (strcmp (mistake, 'bytes'))
    data = fliplr (data);
  end
  d = flipud (wire (data, 64, ! strcmp (mistake, 'bits')));
  at = 1:32;
  if (strcmp (mistake, 'half'))
    at = 33:64;
  end
  d(at) = ! d(at);
  t = mod (m * d, 2);
  if (strcmp (mistake, 'output'))
    t = flipud (t);
  end
  out = bitxor (tonum (t), 2 ^ 32 - 1);
end

% The reference: CRC-32 one bit at a time.
function t = crc32 (data)
  t = 2 ^ 32 - 1;
  poly = hex2dec ('EDB88320');
  for byte = data(:)'
    t = bitxor (t, byte);
    for i = 1:8
      low = mod (t, 2);
      t = floor (t / 2);
      if (low)
        t = bitxor (t, poly);
      end
    end
  end
  t = bitxor (t, 2 ^ 32 - 1);
end

% Gate counts. A gate is a two-input XOR and wires cost nothing.

function m = update_matrix (g, width)
  r = degree (g);
  m = [matrix(powers (r, width, g), r), eye(r)(:,width+1:end)];
end

function m = register_matrix (g, width)
  m = matrix (powers (width, degree (g), g), degree (g));
end

function v = separate_cost (g, width)
  r = degree (g);
  w = sum (update_matrix (g, width), 2);
  both = w;
  if (width >= r)
    both = w + sum (register_matrix (g, width), 2);
  else
    both = sum (matrix (powers (r, width, g), r), 2) + sum (register_matrix (g, width), 2);
  end
  v = [min(r, width) + sum(w - 1), max(w), levels(max (both))];
end

% The greedy pass: build the pair of signals that occurs in the most rows, count
% it as a new signal, stop when no pair occurs twice. k(j,i) with i < j holds the
% number of rows that signals i and j share.
function v = shared_cost (g, width)
  r = degree (g);
  c = update_matrix (g, width);
  n = columns_of (c);
  late = zeros (1, n);
  late(max (width - r, 0) + 1:width) = 1;
  k = tril (c' * c, -1);
  built = 0;
  while (true)
    top = max (k(:));
    if (top < 2)
      break;
    end
    [j, i] = ind2sub (size (k), find (k == top, 1));
    both = c(:,i) .* c(:,j);
    c(:,i) -= both;
    c(:,j) -= both;
    c(:,end+1) = both;
    late(end+1) = max (late(i), late(j)) + 1;
    n++;
    k(n,n) = 0;
    built++;
    for q = [i, j, n]
      share = c(:,q)' * c;
      k(q,1:q-1) = share(1:q-1);
      k(q+1:n,q) = share(q+1:n)';
    end
  end
  depth = max (arrayfun (@(i) levels (c(i,:) * (2 .^ late)'), 1:r));
  v = [min(r, width) + built + sum(sum (c, 2) - 1), depth];
end

% Gates and depth of the multiplier by x^(-8p), every row built alone.
function [gates, depth] = trim_cost (p, g)
  r = degree (g);
  w = sum (matrix (run_on (xpow (-8 * p, g), r, g), r), 2);
  gates = sum (w) - r;
  depth = levels (max (w));
end

% Software tables for CRC-32, table k in column k + 1.

function t = slicing_tables (count)
  v = 0:255;
  for i = 1:8
    v = bitxor (floor (v / 2), hex2dec ('EDB88320') * mod (v, 2));
  end
  t = zeros (256, count);
  t(:,1) = v;
  for k = 2:count
    t(:,k) = bitxor (t(mod (t(:,k-1), 256) + 1, 1), floor (t(:,k-1) / 256));
  end
end

% One word: the register plus the word, its entries and the new register.
function [e, entries, t] = slicing_step (t, chunk, tables)
  n = columns_of (tables);
  low = min (n, 4);
  from_t = zeros (1, n);
  from_t(1:low) = mod (floor (t ./ 256 .^ (0:low-1)), 256);
  index = bitxor (chunk, from_t);
  e = index(1:low) * (256 .^ (0:low-1))';
  entries = tables(sub2ind (size (tables), index + 1, n:-1:1));
  t = 0;
  for v = entries
    t = bitxor (t, v);
  end
end

function t = sliced_crc (data, tables)
  n = columns_of (tables);
  t = 2 ^ 32 - 1;
  whole = numel (data) - mod (numel (data), n);
  for i = 1:n:whole
    [~, ~, t] = slicing_step (t, data(i:i+n-1), tables);
  end
  for byte = data(whole+1:end)
    t = bitxor (tables(bitxor (mod (t, 256), byte) + 1, 1), floor (t / 256));
  end
  t = bitxor (t, 2 ^ 32 - 1);
end

% Multiply a reflected register by the polynomial p.
function v = mirrored_mul (c, p, g)
  r = degree (g);
  v = reflect (mulmod (reflect (c, r), p, g), r);
end

% The checks.

function opening ()
  section ('The token of eleven bits, four bits per clock');
  g = 0b100101;
  trace = run_bits (0, '10100001000', double (g));
  same ('one bit per clock, clocks', numel (trace), '11');
  same ('register after bits 1 to 6', word_list (trace(1:6), 5), '00101 01010 10001 00111 01110 11100');
  same ('register after bits 7 to 11', word_list (trace(7:end), 5), '11101 11010 10001 00111 01110');
  same ('register after each word', word_list (run_words (0, [5 0 8], 4, double (g)), 5), '10001 11101 01110');
  same ('clock rate for 100 Gbit/s at 512 bits per clock, MHz', sprintf ('%.4f', 100e9 / 512 / 1e6), '195.3125');
end

function matrices ()
  section ('The matrix of the token CRC at four bits per clock');
  g = 37;
  same ('x^4 to x^8 mod g', word_list (powers (4, 5, g), 5), '10000 00101 01010 10100 01101');
  same ('ones in rows 0 to 4 of the update', sum (update_matrix (g, 4), 2), '2 1 3 2 2');
  cost = separate_cost (g, 4);
  same ('gates, every row alone, and depth', cost([1 3]), '9 3');
  same ('gates and depth with the shared pair', shared_cost (g, 4), '8 3');
  good = true;
  for s = 0:31
    for d = 0:15
      good = good && run_words (s, d, 4, g) == run_bits (s, dec2bin (d, 4), g)(end);
    end
  end
  require ('all 512 pairs of state and word agree with four single clocks', good);
  section ('CRC-8/SMBUS, one byte per clock');
  m = powers (8, 8, 263);
  same ('x^8 to x^11 mod g', word_list (m(1:4), 8), '00000111 00001110 00011100 00111000');
  same ('x^12 to x^15 mod g', word_list (m(5:8), 8), '01110000 11100000 11000111 10001001');
  same ('the byte 31', sprintf ('%02X', tonum (mod (matrix (m, 8) * tobits (49, 8), 2))), '97');
end

function orders ()
  section ('Bit order');
  eight = double ('12345678');
  same ('CRC-32 of 12345678', hex8 (crc32 (eight)), '9AE0DAAF');
  same ('64-bit engine, no mistake', hex8 (wrong_engine (eight, '')), '9AE0DAAF');
  stated = {'bytes', '00E6BF4F'; 'bits', '20BC386D'; 'columns', 'CE223A0D'; 'half', 'DE86DADA'; 'output', 'F55B0759'};
  for i = 1:rows (stated)
    same (sprintf ('64-bit engine, wrong %s', stated{i,1}), hex8 (wrong_engine (eight, stated{i,1})), stated{i,2});
  end
  same ('CRC-32 of 87654321', hex8 (crc32 (fliplr (eight))), '00E6BF4F');
end

function engines ()
  section ('Every engine against the published values and zlib');
  c = catalog ();
  for i = 1:rows (c)
    form = sprintf ('%%0%dX ', floor ((c{i,2} + 3) / 4));
    found = unique (arrayfun (@(w) engine (c(i,:), double ('123456789'), w), [8 16 32 64 128]));
    same (sprintf ('%s, 8 to 128 bits per clock', c{i,1}), strtrim (sprintf (form, found)), strtrim (sprintf (form, c{i,7})));
  end
  rng = PyRandom (53);
  messages = cell (1, 200);
  for i = 1:200
    n = rng.getrandbits (6, 1) + 1;
    messages{i} = double (rng.getrandbits (8, n))(:)';
  end
  sizes = cellfun (@numel, messages);
  truth = cellfun (@crc32, messages);
  same ('random messages, seed 53', numel (messages), '200');
  same ('shortest and longest, bytes', [min(sizes), max(sizes)], '1 64');
  for width = [8 32 64 256 512]
    good = all (cellfun (@(m) engine (c(13,:), m, width), messages) == truth) ...
           && all (cellfun (@(m) mirrored_engine (m, width), messages) == truth);
    require (sprintf ("both engines give zlib's CRC-32 on all of them, %d bits", width), good);
  end
  for width = [64 512]
    good = all (cellfun (@(m) changed_basis_engine (m, width), messages(1:50)) == truth(1:50));
    require (sprintf ('the engine in the new basis does on the first 50, %d bits', width), good);
  end
end

function gates ()
  section ('XOR gates for CRC-32');
  g = crc32_poly ();
  widths = [8 16 32 64 128 256 512];
  stated = {'114 7 4', '215 10 5', '452 17 6', '937 34 6', '1995 69 7', '3976 138 8', '7989 271 9'};
  for i = 1:7
    same (sprintf ('%d bits, gates alone, largest row, depth', widths(i)), separate_cost (g, widths(i)), stated{i});
  end
  stated = {'71 5', '125 6', '254 6', '452 7', '839 9'};
  for i = 1:5
    same (sprintf ('%d bits, gates and depth after sharing', widths(i)), shared_cost (g, widths(i)), stated{i});
  end
  stated = [7 10 17 19 20 21 21];
  for i = 1:7
    same (sprintf ('%d bits, register bits in the largest row', widths(i)), ...
          max (sum (register_matrix (g, widths(i)), 2)), stated(i));
  end
  same ('average ones in a row at 512 bits', sprintf ('%.1f', sum (matrix (powers (32, 512, g), 32)(:)) / 32), '249.7');
end

function tables ()
  section ('Slicing');
  g = crc32_poly ();
  t = slicing_tables (16);
  same ('the entry of index 01 in tables 0 to 3', hex8 (t(2,1:4)), '77073096 191B3141 01C26A37 B8BC6765');
  good = true;
  for k = 0:15
    p = xpow (32 + 8 * k, g);
    for b = 0:255
      good = good && t(b+1,k+1) == reflect (mulmod (p, reflect (b, 8), g), 32);
    end
  end
  require ('entry b of table k is b times x^(32+8k)', good);
  stated = {'CBCCCDCE', '96929935 99770513 674F9842 0CB61B38', '641C1F5C';
            '5C2B2969', '462EB889 379C7D6F 7670FD69 62DD1DDF', '651F2550'};
  eight = double ('12345678');
  reg = 2 ^ 32 - 1;
  for i = 1:2
    [e, entries, reg] = slicing_step (reg, eight(4*i-3:4*i), t(:,1:4));
    same (sprintf ('word %d, register plus word', i - 1), hex8 (e), stated{i,1});
    same (sprintf ('word %d, the four entries', i - 1), hex8 (entries), stated{i,2});
    same (sprintf ('word %d, register after it', i - 1), hex8 (reg), stated{i,3});
  end
  same ('inverted', hex8 (sliced_crc (eight, t(:,1:4))), '9AE0DAAF');
  require ('slicing by 4, 8 and 16 gives CBF43926', ...
           all (arrayfun (@(n) sliced_crc (double ('123456789'), t(:,1:n)), [4 8 16]) == hex2dec ('CBF43926')));
  same ('bytes in 1, 4, 8 and 16 tables', 1024 * [1 4 8 16], '1024 4096 8192 16384');
  same ('KiB in one table indexed by 16 bits', 2 ^ 18 / 2 ^ 10, '256');
  same ('GiB in one table indexed by 32 bits', 2 ^ 34 / 2 ^ 30, '16');
  same ('cycles per byte, 6.55 over 2.15', sprintf ('%.2f', 6.55 / 2.15), '3.05');
end

function pieces ()
  section ('Combining pieces');
  g = crc32_poly ();
  a = crc32 (double ('1234'));
  b = crc32 (double ('56789'));
  same ('CRC-32 of 1234 and of 56789', hex8 ([a, b]), '9BE3E0A3 131DA070');
  same ('x^40 mod g', hex8 (xpow (40, g)), 'D219C1DC');
  moved = mirrored_mul (a, xpow (40, g), g);
  same ('x^40 times the first', hex8 (moved), 'D8E99956');
  same ('the sum', hex8 (bitxor (moved, b)), 'CBF43926');
  h = hex2dec ('18005');
  modbus = catalog ()(8,:);
  a = engine (modbus, double ('1234'), 8);
  b = engine (modbus, double ('56789'), 8);
  same ('MODBUS of 1234 and of 56789', sprintf ('%04X %04X', a, b), '30BA 90C5');
  plain = bitxor (mirrored_mul (a, xpow (40, h), h), b);
  fixed = bitxor (mirrored_mul (bitxor (a, 65535), xpow (40, h), h), b);
  same ('without and with the constant', sprintf ('%04X %04X', plain, fixed), '4B13 4B37');
  change = mirrored_mul (3, xpow (40, g), g);
  same ('the change of 35 to 36 with four bytes behind it', hex8 (change), '47A07AD0');
  other = crc32 (double ('123466789'));
  same ('CRC-32 of 123466789', hex8 (other), '8C5443F6');
  require ('the two agree', bitxor (change, hex2dec ('CBF43926')) == other);
  same ('squarings for a piece of 2^20 bytes', degree (8 * 2 ^ 20), '23');
  text = double ('123456789ABCDEF0');
  words = wire (text, 32, true);
  words(:,1) = ! words(:,1);
  m = matrix (powers (32, 32, g), 32);
  lanes = [0 0];
  for i = 0:3
    k = mod (i, 2) + 1;
    lanes(k) = bitxor (mulmod (lanes(k), xpow (64, g), g), tonum (mod (m * words(:,i+1), 2)));
  end
  total = bitxor (mulmod (lanes(1), xpow (32, g), g), lanes(2));
  require ('two interleaved engines give CRC-32 of 123456789ABCDEF0', ...
           bitxor (reflect (total, 32), 2 ^ 32 - 1) == crc32 (text));
end

function partial ()
  section ('An incomplete last word');
  g = 37;
  one_over = xpow (-1, g);
  same ('one over x for the token generator', word_list (one_over, 5), '10010');
  start = mulmod (31, one_over, g);
  same ('the start 11111 divided by x', word_list (start, 5), '11101');
  same ('zero in front, from 11101', word_list (run_words (start, [5 0 8], 4, g), 5), '10010 01000 11001');
  trace = run_words (31, [10 1 0], 4, g);
  same ('zero behind, from 11111', word_list (trace, 5), '00001 10101 10111');
  same ('one bit per clock from 11111', word_list (run_bits (31, '10100001000', g)(end), 5), '11001');
  last = mulmod (trace(end), one_over, g);
  same ('the last one divided by x, then inverted', word_list ([last, bitxor(last, 31)], 5), '11001 00110');
  h = crc32_poly ();
  raw = bitxor (crc32 ([double('123456789'), 0, 0, 0]), 2 ^ 32 - 1);
  same ('the register after 123456789 and three zero bytes', hex8 (raw), '882AA7CB');
  back = mirrored_mul (raw, xpow (-24, h), h);
  same ('times x^(-24)', hex8 (back), '340BC6D9');
  same ('inverted', hex8 (bitxor (back, 2 ^ 32 - 1)), 'CBF43926');
  cost = arrayfun (@(p) trim_cost (p, h), 1:63);
  stated = {8, '7 2610', '3 825'; 16, '15 6327', '4 1309'; 32, '31 13848', '5 1784'; 64, '63 29099', '6 2245'};
  for i = 1:4
    n = stated{i,1};
    same (sprintf ('%d bits, one multiplier for each count, gates', 8 * n), [n - 1, sum(cost(1:n-1))], stated{i,2});
    steps = 2 .^ (0:degree (n) - 1);
    same (sprintf ('%d bits, stages in a row, gates', 8 * n), [numel(steps), sum(cost(steps))], stated{i,3});
  end
  same ('gates for x^-8, x^-16 and x^-32', cost([1 2 4]), '128 242 455');
  depth = zeros (1, 3);
  for i = 1:3
    [~, depth(i)] = trim_cost (2 ^ (i - 1), h);
  end
  same ('their depths', depth, '4 4 5');
end

% T, its inverse, the new loop and the new data matrix.
function [t, inv2, loop, v] = basis_facts (width, g)
  r = degree (g);
  t = matrix (new_basis (width, g), r);
  inv2 = inverse (t);
  loop = mod (inv2 * mod (register_matrix (g, width) * t, 2), 2);
  v = mod (inv2 * matrix (powers (r, width, g), r), 2);
end

function pipelines ()
  section ('Pipelining');
  g = 37;
  [t, inv2, loop, v] = basis_facts (4, g);
  same ('T for the token CRC, columns 0 to 4', word_list (tonum (t), 5), '00001 10000 01101 01110 11011');
  same ('its inverse', word_list (tonum (inv2), 5), '00001 01101 11011 11110 00010');
  same ('the new data matrix, columns 0 to 3', word_list (tonum (v), 5), '11010 10011 11001 00100');
  same ('the new loop, columns 0 to 4', word_list (tonum (loop), 5), '00010 00100 01000 10000 00101');
  words = [5 0 8];
  states = zeros (1, 3);
  reg = 0;
  for i = 1:3
    reg = bitxor (timesx (reg, g), tonum (mod (v * tobits (words(i), 4), 2)));
    states(i) = reg;
  end
  same ('the token words in the new register', word_list (states, 5), '00011 00110 01000');
  same ('and back in the old basis', word_list (tonum (mod (t * tobits (reg, 5), 2)), 5), '01110');
  h = crc32_poly ();
  serial = matrix (powers (1, 32, h), 32);
  widths = [32 64 128 256 512];
  most = @(m) max (sum (m, 2));
  for w = widths
    [t, inv2, loop, v] = basis_facts (w, h);
    require (sprintf ('%d bits, the loop is the bit-serial register', w), isequal (loop, serial));
    data = matrix (powers (32, w, h), 32);
    found = [levels(most (register_matrix (h, w)) + 1), levels(most (data)), levels(most (loop) + 1), ...
             levels(most (v)), levels(most (t))];
    same (sprintf ('%d bits, levels of loop, data, new loop, new data, output', w), found, ...
          sprintf ('5 %d 2 %d 5', round (log2 (w)), round (log2 (w))));
  end
  same ('512 bits, ones in the data matrix, before and after', [sum(data(:)), sum(v(:))], '7989 8296');
  same ('512 bits, ones in the loop, before and after', [sum(register_matrix (h, 512)(:)), sum(loop(:))], '523 45');
  same ('512 bits, ones in the output matrix', sum (t(:)), '503');
  c = 2 ^ 32 + hex2dec ('1EDC6F41');
  good = true;
  for w = widths
    [~, ~, loop] = basis_facts (w, c);
    good = good && isequal (loop, matrix (powers (1, 32, c), 32));
  end
  require ('CRC-32C has the same property at every one of these widths', good);
  require ('(x + 1)^2 has no such basis at two bits per clock', isempty (inverse (matrix (new_basis (2, 5), 2))));
end

% Whether some a(x) of degree 1 or more has a square that divides g(x).
function yes = repeated_factor (g)
  a = g;
  b = bitand (floor (g / 2), hex2dec ('5555'));
  while b
    while a && degree (a) >= degree (b)
      a = bitxor (a, b * 2 ^ (degree (a) - degree (b)));
    end
    [a, b] = deal (b, a);
  end
  yes = a != 1;
end

function exercises ()
  section ('Small generators and the exercises');
  small = [];
  for r = 2:8
    small = [small, (2 ^ r + 1):2:(2 ^ (r + 1) - 1)];
  end
  plain = ! arrayfun (@repeated_factor, small);
  same ('generators of degree 2 to 8, and those with no repeated factor', [numel(small), sum(plain)], '254 169');
  good = true;
  for i = 1:numel (small)
    for w = [2 4 8]
      found = ! isempty (inverse (matrix (new_basis (w, small(i)), degree (small(i)))));
      good = good && found == plain(i);
    end
  end
  require ('the new basis exists exactly for those, at 2, 4 and 8 bits', good);
  g = 37;
  same ('the token in two clocks of eight bits', word_list (run_words (0, [5 8], 8, g), 5), '10001 01110');
  same ('x^5 to x^9 mod g for the token', word_list (powers (5, 5, g), 5), '00101 01010 10100 01101 11010');
  same ('clock rate for 400 Gbit/s at 1024 bits per clock, MHz', 400e9 / 1024 / 1e6, '390.625');
  t = slicing_tables (1);
  same ('entry 96 of table 0', hex8 (t(151, 1)), '196C3671');
  h = hex2dec ('18005');
  same ('MODBUS, x^40 times FFFF', sprintf ('%04X', mirrored_mul (65535, xpow (40, h), h)), '0024');
end

opening ();
matrices ();
orders ();
engines ();
gates ();
tables ();
pieces ();
partial ();
pipelines ();
exercises ();
printf ('\nAll chapter 53 numbers reproduced.\n');
