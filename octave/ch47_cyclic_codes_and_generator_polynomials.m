% Reproduce every number in chapter 47 of Error Correction Coding,
% "Cyclic Codes and Generator Polynomials", in GNU Octave.
%
% Run it from the repository root:
%
%     octave --no-window-system --norc --quiet octave/ch47_cyclic_codes_and_generator_polynomials.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge
% packages. It is the Octave twin of
% python/ch47_cyclic_codes_and_generator_polynomials.py and prints the same
% lines, which tools/compare-routes.sh checks.
%
% Each check prints the value computed here beside the value the chapter
% states, and the program stops with exit status 1 at the first pair that
% disagrees. A binary word of length n and a polynomial over GF(2) of degree
% below n are the same whole number, whose bit i is the coefficient of x^i, and
% every one is small enough for a double to hold exactly. Addition is bitxor
% and multiplication is the carry-less product. A set of words is a sorted row
% of such numbers. A polynomial over GF(3) is a row of digits, lowest degree
% first, printed highest degree first like the binary words.

1;

function same (label, c, s)
  if (isnumeric (c) || islogical (c))
    c = jn (c);
  end
  printf ('  %-62s %-16s %s\n', label, c, s);
  if (~strcmp (c, s))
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
  printf ('  %-62s %s\n', label, word);
  if (~ok)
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

function s = bits (a, width)
  % One or more words as bits, highest degree first, joined by spaces.
  parts = cell (1, numel (a));
  for i = 1:numel (a)
    parts{i} = dec2bin (a(i), width);
  end
  s = strjoin (parts, ' ');
end

function s = poly (a)
  s = bits (a, 1);
end

% Binary polynomials and words

function d = degree (a)
  d = -1;
  while (a >= 1)
    a = floor (a / 2);
    d = d + 1;
  end
end

function r = clmul (a, b)
  r = 0;
  while (b > 0)
    if (mod (b, 2) == 1)
      r = bitxor (r, a);
    end
    a = 2 * a;
    b = floor (b / 2);
  end
end

function [q, a] = divmod2 (a, g)
  q = 0;
  dg = degree (g);
  da = degree (a);
  while (a > 0 && da >= dg)
    q = q + 2 ^ (da - dg);
    a = bitxor (a, g * 2 ^ (da - dg));
    da = degree (a);
  end
end

function r = rem2 (a, g)
  [~, r] = divmod2 (a, g);
end

function a = gcd2 (a, b)
  while (b > 0)
    t = rem2 (a, b);
    a = b;
    b = t;
  end
end

function r = xpow (e, p)
  % x^e modulo p, one multiplication by x at a time.
  r = rem2 (1, p);
  for i = 1:e
    r = rem2 (2 * r, p);
  end
end

function c = rotate (c, n, j)
  for i = 1:j
    top = floor (c / 2 ^ (n - 1));
    c = 2 * (c - top * 2 ^ (n - 1)) + top;
  end
end

function r = reverse (a, width)
  r = zeros (size (a));
  for i = 0:width - 1
    r = r + mod (floor (a / 2 ^ i), 2) * 2 ^ (width - 1 - i);
  end
end

function w = weight (a)
  w = zeros (size (a));
  while (any (a > 0))
    w = w + mod (a, 2);
    a = floor (a / 2);
  end
end

function s = xorsum (v)
  s = 0;
  for i = 1:numel (v)
    s = bitxor (s, v(i));
  end
end

function out = spanned (basis)
  out = 0;
  for b = basis
    out = [out, bitxor(out, b)];
  end
  out = unique (out);
end

function out = shifts (g, n)
  out = g * 2 .^ (n - degree (g) - 1:-1:0);
end

function words = multiples (g, n)
  % Every multiple of g of degree below n, which is the word 0 alone for degree n.
  if (degree (g) >= n)
    words = 0;
  else
    words = spanned (shifts (g, n));
  end
end

function ok = is_cyclic (words, n)
  ok = isequal (sort (rotate (words, n, 1)), sort (words));
end

function d = min_weight (words)
  w = weight (words);
  w = w(w > 0);
  if (isempty (w))
    d = 0;
  else
    d = min (w);
  end
end

function s = weight_counts (words, n)
  w = weight (words);
  s = '';
  for i = 0:n
    c = sum (w == i);
    if (c > 0)
      s = [s, sprintf('%d:%d ', i, c)];
    end
  end
  s = strtrim (s);
end

function ok = is_irreducible (p)
  ok = true;
  for d = 2:2 ^ (floor (degree (p) / 2) + 1) - 1
    if (rem2 (p, d) == 0)
      ok = false;
      return;
    end
  end
end

function out = factors (n)
  f = 2 ^ n + 1;
  out = [];
  d = 2;
  while (degree (f) > 0)
    if (2 * degree (d) > degree (f))
      out(end + 1) = f;
      break;
    end
    [q, r] = divmod2 (f, d);
    if (r == 0)
      out(end + 1) = d;
      f = q;
    else
      d = d + 1;
    end
  end
end

function out = divisors (fs)
  out = 1;
  for f = fs
    more = zeros (size (out));
    for i = 1:numel (out)
      more(i) = clmul (out(i), f);
    end
    out = unique ([out, more]);
  end
end

function e = order_of_x (p)
  a = rem2 (2, p);
  e = 1;
  while (a ~= 1)
    a = rem2 (2 * a, p);
    e = e + 1;
  end
end

function q = check_poly (g, n)
  [q, r] = divmod2 (2 ^ n + 1, g);
  if (r ~= 0)
    error ('not a divisor of x^n + 1');
  end
end

function r = reciprocal (a)
  r = reverse (a, degree (a) + 1);
end

function c = systematic (m, g)
  c = m * 2 ^ degree (g);
  c = bitxor (c, rem2 (c, g));
end

function out = orthogonal (basis, n)
  % Every word of length n that meets each given word in an even number of places.
  out = 0:2 ^ n - 1;
  for r = basis
    out = out(mod (weight (bitand (out, r)), 2) == 0);
  end
end

function out = remainders (exponents, g)
  out = zeros (size (exponents));
  for i = 1:numel (exponents)
    out(i) = rem2 (2 ^ exponents(i), g);
  end
end

function out = sumset (a, b)
  t = bitxor (repmat (a(:), 1, numel (b)), repmat (b(:)', numel (a), 1));
  out = unique (t(:)');
end

function n = height_of (m)
  n = size (m, 1);
end

% Ternary polynomials

function r = rem3 (a, g)
  % The remainder of a by a monic g over GF(3), padded to deg g digits.
  dg = numel (g) - 1;
  for i = numel (a):-1:dg + 1
    a(i - dg:i) = mod (a(i - dg:i) - a(i) * g, 3);
  end
  a = [a, zeros(1, dg)];
  r = a(1:dg);
end

function s = digits (a)
  s = sprintf ('%d', fliplr (a));
end

function d = min_weight3 (g, n)
  % The minimum distance of the multiples of g over GF(3), from every message.
  k = n - numel (g) + 1;
  d = n + 1;
  for v = 1:3 ^ k - 1
    m = mod (floor (v ./ 3 .^ (0:k - 1)), 3);
    d = min (d, sum (mod (conv (m, g), 3) ~= 0));
  end
end

% The checks

function check_opening ()
  section ('Opening');
  code = multiples (11, 7);
  same ('words of the code', numel (code), '16');
  require ('every rotation of every word is a word', is_cyclic (code, 7));
  orbit = zeros (1, 7);
  for j = 0:6
    orbit(j + 1) = rotate (11, 7, j);
  end
  same ('rotations of 0001011', bits (orbit, 7), ...
        '0001011 0010110 0101100 1011000 0110001 1100010 1000101');
  sizes = [];
  left = code;
  for start = [0, 11, 29, 127]
    group = zeros (1, 7);
    for j = 0:6
      group(j + 1) = rotate (start, 7, j);
    end
    group = unique (group);
    if (~all (ismember (group, left)))
      error ('an orbit left the code');
    end
    sizes(end + 1) = numel (group);
    left = setdiff (left, group);
  end
  if (~isempty (left))
    error ('words left over');
  end
  same ('sizes of the groups that rotation runs through', sizes, '1 7 7 1');
  same ('first word of the weight-4 group', bits (29, 7), '0011101');
  same ('words of each weight', weight_counts (code, 7), '0:1 3:7 4:7 7:1');
  same ('bits in the block P of a (127,120) code', 120 * 7, '840');
  same ('bits in the coefficients of a degree-7 generator', 7 + 1, '8');
  require ('x^7 + x + 1 divides x^127 + 1', bitxor (xpow (127, 131), 1) == 0);
  same ('order of x modulo x^7 + x + 1', order_of_x (131), '127');
end

function check_shift ()
  section ('A shift is multiplication by x');
  c = bin2dec ('1000101');
  same ('x c(x) for c = 1000101, before reduction', poly (2 * c), '10001010');
  same ('reduced modulo x^7 + 1', bits (rem2 (2 * c, 129), 7), '0001011');
  same ('rotated one place left', bits (rotate (c, 7, 1), 7), '0001011');
  ok = true;
  for w = 0:127
    for j = 0:6
      ok = ok && rem2 (w * 2 ^ j, 129) == rotate (w, 7, j);
    end
  end
  require ('x^j c(x) mod x^7 + 1 is c rotated j places, all 128 words', ok);
  same ('ternary 2012 times x modulo x^4 - 1', digits (rem3 ([0, 2, 1, 0, 2], [2, 0, 0, 0, 1])), '0122');
  require ('{000, 110} is not cyclic', ~is_cyclic ([0, 6], 3));
  same ('110 rotated', bits (rotate (6, 3, 1), 3), '101');
end

function check_ideals ()
  section ('Cyclic codes are ideals');
  masks = [];
  for a = 0:7
    for b = 0:7
      for c = 0:7
        masks(end + 1) = sum (2 .^ spanned ([a, b, c]));
      end
    end
  end
  masks = unique (masks);
  same ('subspaces of the words of length 3', numel (masks), '16');
  cyc = {};
  for m = masks
    words = find (bitget (m, 1:8)) - 1;
    if (is_cyclic (words, 3))
      cyc{end + 1} = words;
    end
  end
  [sizes, order] = sort (cellfun (@numel, cyc), 'descend');
  cyc = cyc(order);
  same ('of which cyclic', numel (cyc), '4');
  same ('their sizes', sizes, '8 4 2 1');
  same ('the cyclic code with four words', bits (cyc{2}, 3), '000 011 101 110');
  same ('the cyclic code with two words', bits (cyc{3}, 3), '000 111');
  ds = divisors (factors (3));
  same ('divisors of x^3 + 1', poly (ds), '1 11 111 1001');
  ok = true;
  for i = 1:4
    ok = ok && isequal (cyc{i}, multiples (ds(i), 3));
  end
  require ('they are the multiples of the divisors', ok);
end

function check_generator ()
  section ('The generator polynomial');
  same ('factors of x^7 + 1', poly (factors (7)), '11 1011 1101');
  divs = divisors (factors (7));
  same ('divisors of x^7 + 1', numel (divs), '8');
  seven = [1, 3, 11, 13, 29, 23, 127, 129];
  require ('they are the eight in the table', isequal (sort (seven), divs));
  stated = {'7 128 1', '6 64 2', '4 16 3', '4 16 3', '3 8 4', '3 8 4', '1 2 7', '0 1 0'};
  for i = 1:8
    g = seven(i);
    words = multiples (g, 7);
    same (['k, words, d for ', poly(g)], [7 - degree(g), numel(words), min_weight(words)], stated{i});
    require ([poly(g), ' gives a cyclic code'], is_cyclic (words, 7));
  end
  same ('remainder of x^7 + 1 by x^2 + x + 1', poly (rem2 (129, 7)), '11');
  bad = multiples (7, 7);
  same ('multiples of 111 of degree below 7', numel (bad), '32');
  require ('they are not closed under rotation', ~is_cyclic (bad, 7));
  same ('1110000 rotated', bits (rotate (112, 7, 1), 7), '1100001');
  same ('its remainder by 111', poly (rem2 (97, 7)), '11');
  same ('gcd of 111 and x^7 + 1', poly (gcd2 (7, 129)), '1');
  same ('factors of x^15 + 1', poly (factors (15)), '11 111 10011 11001 11111');
  ks = [];
  ds = [];
  for g = divisors (factors (15))
    if (degree (g) < 15)
      ks(end + 1) = 15 - degree (g);
      ds(end + 1) = min_weight (multiples (g, 15));
    end
  end
  same ('cyclic codes of length 15, the zero code included', numel (ks) + 1, '32');
  same ('dimensions that occur', unique (ks), '1 2 3 4 5 6 7 8 9 10 11 12 13 14 15');
  best = zeros (1, 15);
  for k = 1:15
    best(k) = max (ds(ks == k));
  end
  same ('largest distance, k = 1 to 15', best, '15 10 5 8 7 6 5 4 4 4 3 2 2 2 1');
  same ('smallest distance at k = 11', min (ds(ks == 11)), '2');
  same ('distances of the codes with k = 11', sort (ds(ks == 11)), '2 3 3');
end

function check_matrix ()
  section ('The generator matrix');
  same ('rows of G for 1011', bits (shifts (11, 7), 7), '1011000 0101100 0010110 0001011');
  same ('m(x) g(x) for the message 1101', bits (clmul (13, 11), 7), '1111111');
  same ('m(x) g(x) for the message 1010', bits (clmul (10, 11), 7), '1001110');
  same ('m(x) g(x) for the message 1111', bits (clmul (15, 11), 7), '1101001');
end

function check_parity ()
  section ('The parity-check polynomial');
  h = check_poly (11, 7);
  same ('h for g = 1011', poly (h), '10111');
  same ('its reciprocal', poly (reciprocal (h)), '11101');
  same ('(x + 1)(x^3 + x^2 + 1)', poly (clmul (3, 13)), '10111');
  same ('(x + 1)(x^3 + x + 1)', poly (clmul (3, 11)), '11101');
  hrows = shifts (reciprocal (h), 7);
  same ('rows of H', bits (hrows, 7), '1110100 0111010 0011101');
  code = multiples (11, 7);
  dual = spanned (hrows);
  ok = true;
  for a = shifts (11, 7)
    ok = ok && all (mod (weight (bitand (a, hrows)), 2) == 0);
  end
  require ('every row of G meets every row of H evenly', ok);
  require ('H gives exactly the words orthogonal to the code', isequal (dual, orthogonal (code, 7)));
  require ('the dual lies inside the code', all (ismember (dual, code)));
  same ('weights of the dual', weight_counts (dual, 7), '0:1 4:7');
  passed = [];
  for w = 0:127
    if (rem2 (clmul (w, h), 129) == 0)
      passed(end + 1) = w;
    end
  end
  require ('c(x) h(x) = 0 modulo x^7 + 1 exactly for the 16 words', isequal (passed, code));
  c = bin2dec ('1101001');
  same ('c(x) h(x) for c = 1101001', poly (clmul (c, h)), '11110001111');
  same ('reduced modulo x^7 + 1', poly (rem2 (clmul (c, h), 129)), '0');
  same ('with the bit of x^4 flipped, 1111001', bits (rem2 (clmul (bitxor (c, 16), h), 129), 7), '1110010');
  same ('x^4 h(x) modulo x^7 + 1', bits (rem2 (h * 16, 129), 7), '1110010');
  gens = [1, 3, 11, 13, 29, 23, 127, 129];
  want = {'10000001', '1111111', '11101', '10111', '1011', '1101', '11', '1'};
  for i = 1:8
    dg = reciprocal (check_poly (gens(i), 7));
    same (['generator of the dual for ', poly(gens(i))], poly (dg), want{i});
    require (['checked against all 128 words for ', poly(gens(i))], ...
             isequal (multiples (dg, 7), orthogonal (multiples (gens(i), 7), 7)));
  end
end

function check_systematic ()
  section ('Systematic encoding by division');
  g = 11;
  same ('x^3, x^4, x^5, x^6 modulo 1011', bits (remainders (3:6, g), 3), '011 110 111 101');
  a = bin2dec ('1101000');
  [q, r] = divmod2 (a, g);
  same ('1101000 divided by 1011, quotient', poly (q), '1111');
  same ('and remainder', bits (r, 3), '001');
  seen = [];
  while (a > 0 && degree (a) >= 3)
    a = bitxor (a, g * 2 ^ (degree (a) - 3));
    seen(end + 1) = a;
  end
  same ('the dividend after each subtraction', bits (seen, 7), '0110000 0011100 0001010 0000001');
  same ('the codeword for 1101', bits (systematic (13, g), 7), '1101001');
  same ('101 + 111 + 011', bits (xorsum ([5, 7, 3]), 3), '001');
  basis = [systematic(8, g), systematic(4, g), systematic(2, g), systematic(1, g)];
  same ('rows of the systematic G', bits (basis, 7), '1000101 0100111 0010110 0001011');
  code = multiples (g, 7);
  require ('both matrices give the same 16 words', isequal (spanned (basis), code));
  require ('the four bits on the left take all 16 values', isequal (sort (floor (code / 8)), 0:15));
  same ('remainder of 1111001 by 1011', bits (rem2 (121, g), 3), '110');
  same ('remainder of x^4 by 1011', bits (rem2 (16, g), 3), '110');
end

function check_hamming ()
  section ('The Hamming code seen as cyclic');
  cols = remainders (6:-1:0, 11);
  same ('x^6 to x^0 modulo 1011', bits (cols, 3), '101 111 110 011 100 010 001');
  require ('they are the seven nonzero triples', isequal (sort (cols), 1:7));
  ps = [7, 11, 19, 37, 67, 131, 285];
  ns = {'3', '7', '15', '31', '63', '127', '255'};
  for i = 1:7
    p = ps(i);
    n = order_of_x (p);
    same (['order of x modulo ', poly(p)], n, ns{i});
    powers = zeros (1, n);
    a = 1;
    for j = 1:n
      powers(j) = a;
      a = rem2 (2 * a, p);
    end
    require (sprintf ('its %d powers are the nonzero %d-bit words', n, degree (p)), isequal (sort (powers), 1:n));
  end
  same ('least distance for 10011 at length 15', min_weight (multiples (19, 15)), '3');
  same ('order of x modulo 11111', order_of_x (31), '5');
  require ('11111 is irreducible and divides x^15 + 1', is_irreducible (31) && rem2 (2 ^ 15 + 1, 31) == 0);
  same ('least distance for 11111 at length 15', min_weight (multiples (31, 15)), '2');
  require ('x^5 + 1 is one of its words', rem2 (33, 31) == 0);
  basis = [70, 35, 21, 15];
  code = spanned (basis);
  require ('the code of Linear Codes is not cyclic', ~is_cyclic (code, 7));
  same ('1000110 rotated', bits (rotate (70, 7, 1), 7), '0001101');
  require ('0001101 is not one of its words', ~ismember (13, code));
  same ('its word with message 0001', bits (code(floor (code / 8) == 1), 7), '0001111');
  b4 = mod (floor (code / 8), 2);
  b3 = mod (floor (code / 16), 2);
  swapped = sort (code - 8 * b4 - 16 * b3 + 16 * b4 + 8 * b3);
  require ('with coordinates 3 and 4 swapped it is cyclic', is_cyclic (swapped, 7));
  require ('and it is the code of 1101', isequal (swapped, multiples (13, 7)));
  same ('x^3, x^4, x^5, x^6 modulo 1101', bits (remainders (3:6, 13), 3), '101 111 011 110');
  orders = perms (mod (basis, 8));
  good = [];
  for i = 1:height_of (orders)
    if (is_cyclic (spanned ([64, 32, 16, 8] + orders(i, :)), 7))
      good = [good; orders(i, :)];
    end
  end
  same ('orders of the four check rows that give a cyclic code', height_of (good), '2');
  require ('the cyclic code of 1011 is one of them', ismember (remainders (6:-1:3, 11), good, 'rows'));
  bitrows = zeros (16, 7);
  for i = 1:7
    bitrows(:, i) = mod (floor (code' / 2 ^ (i - 1)), 2);
  end
  all_orders = perms (1:7);
  found = zeros (height_of (all_orders), 16);
  for i = 1:height_of (all_orders)
    found(i, :) = sort (bitrows(:, all_orders(i, :)) * (2 .^ (0:6))')';
  end
  found = unique (found, 'rows');
  same ('different codes from all 5,040 orders of the coordinates', height_of (found), '30');
  n = 0;
  for i = 1:height_of (found)
    n = n + is_cyclic (found(i, :), 7);
  end
  same ('of which cyclic', n, '2');
end

function check_worked ()
  section ('Worked examples');
  g = 19;
  m = bin2dec ('10010110100');
  same ('powers x^4 to x^14 modulo 10011', bits (remainders (4:14, g), 4), ...
        '0011 0110 1100 1011 0101 1010 0111 1110 1111 1101 1001');
  same ('weight of the message', weight (m), '5');
  e = 14:-1:0;
  same ('degrees present in x^4 m(x)', e(mod (floor (m * 16 ./ 2 .^ e), 2) == 1), '14 11 9 8 6');
  same ('1001 + 1110 + 1010 + 0101 + 1100', bits (xorsum ([9, 14, 10, 5, 12]), 4), '0100');
  c = systematic (m, g);
  same ('the codeword', bits (c, 15), '100101101000100');
  same ('its weight', weight (c), '6');
  same ('its remainder by 10011', rem2 (c, g), '0');
  same ("generator of the (15,11) code's dual", poly (reciprocal (check_poly (g, 15))), '111101011001');
  g = 29;
  h = check_poly (g, 7);
  same ('h for g = 11101', poly (h), '1101');
  same ('its reciprocal', poly (reciprocal (h)), '1011');
  same ('rows of H', bits (shifts (reciprocal (h), 7), 7), '1011000 0101100 0010110 0001011');
  same ('the eight words', bits (multiples (g, 7), 7), ...
        '0000000 0011101 0100111 0111010 1001110 1010011 1101001 1110100');
  same ('the word for the message 101', bits (systematic (5, g), 7), '1010011');
  same ('x^4, x^5, x^6 modulo 11101', bits (remainders (4:6, g), 4), '1101 0111 1110');
  xn = [2, 0, 0, 0, 1];
  same ('(x + 2)(x + 1)(x^2 + 1) over GF(3)', ...
        digits (mod (conv (conv ([2, 1], [1, 1]), [1, 0, 1]), 3)), digits (xn));
  require ('x^2 + 1 has no root in GF(3)', all (mod ((0:2) .^ 2 + 1, 3) ~= 0));
  found = {};
  for r = 0:4
    names = {};
    for v = 0:3 ^ r - 1
      d = [mod(floor (v ./ 3 .^ (0:r - 1)), 3), 1];
      if (~any (rem3 (xn, d)))
        names{end + 1} = digits (d);
      end
    end
    found = [found, sort(names)];
  end
  same ('monic divisors of x^4 - 1 over GF(3)', strjoin (found, ' '), '1 11 12 101 102 1111 1212 10002');
  g3 = [1, 0, 1];
  shifted = [0, 0, 2, 1];
  same ('x^2 m(x) for the message 12', digits (shifted), '1200');
  r = rem3 (shifted, g3);
  same ('its remainder by x^2 + 1', digits (r), '21');
  same ('the codeword', digits ([mod(-r, 3), 2, 1]), '1212');
  same ('without the change of sign', digits ([r, 2, 1]), '1221');
  same ('remainder of 1221 by x^2 + 1', digits (rem3 ([r, 2, 1], g3)), '12');
  same ('words of the code', 3 ^ 2, '9');
  same ('its minimum distance', min_weight3 (g3, 4), '2');
  same ('factors of x^6 + 1', poly (factors (6)), '11 11 111 111');
  d6 = divisors (factors (6));
  same ('divisors of x^6 + 1', poly (d6), '1 11 101 111 1001 10101 11011 111111 1000001');
  ks = [];
  ds = [];
  for d = d6
    ks(end + 1) = 6 - degree (d);
    ds(end + 1) = min_weight (multiples (d, 6));
  end
  same ('their dimensions', ks, '6 5 4 4 3 2 2 1 0');
  same ('their distances', ds, '1 2 2 2 2 3 4 6 0');
  same ('words for 10101', bits (multiples (21, 6), 6), '000000 010101 101010 111111');
  same ('words for 11011', bits (multiples (27, 6), 6), '000000 011011 101101 110110');
  same ('products of a subset of the four listed factors', 2 ^ 4, '16');
end

function check_exercises ()
  section ('Exercises');
  c = bin2dec ('1011000');
  same ('1011000 rotated three places', bits (rotate (c, 7, 3), 7), '1000101');
  same ('rotated one place', bits (rotate (c, 7, 1), 7), '0110001');
  same ('x^3 (x^6 + x^4 + x^3) modulo x^7 + 1', bits (rem2 (c * 8, 129), 7), '1000101');
  [q, r] = divmod2 (bin2dec ('1010000'), 11);
  same ('1010000 divided by 1011', [poly(q), ' ', bits(r, 3)], '1001 011');
  same ('the systematic word for 1010', bits (systematic (10, 11), 7), '1010011');
  same ('1001 times 1011', bits (clmul (9, 11), 7), '1010011');
  same ('factors of x^9 + 1', poly (factors (9)), '11 111 1001001');
  d9 = divisors (factors (9));
  same ('divisors of x^9 + 1', numel (d9), '8');
  same ('dimensions, largest first', sort (9 - arrayfun (@degree, d9), 'descend'), '9 8 7 6 3 2 1 0');
  same ('distance for x^6 + x^3 + 1', min_weight (multiples (73, 9)), '3');
  ok_even = true;
  ok_ones = true;
  for n = [7, 9, 15]
    for g = divisors (factors (n))
      if (degree (g) == n)
        continue;
      end
      words = multiples (g, n);
      even = all (mod (weight (words), 2) == 0);
      ok_even = ok_even && even == (rem2 (g, 3) == 0);
      ok_ones = ok_ones && any (words == 2 ^ n - 1) == (rem2 (g, 3) ~= 0);
    end
  end
  require ('x + 1 divides g exactly when all weights are even, n = 7, 9, 15', ok_even);
  require ('and the all-ones word is present exactly when it does not', ok_ones);
  a = multiples (11, 7);
  b = multiples (13, 7);
  same ('words shared by the codes of 1011 and 1101', bits (intersect (a, b), 7), '0000000 1111111');
  same ('words of their sum', numel (sumset (a, b)), '128');
  ok = true;
  for n = [7, 9]
    ds = divisors (factors (n));
    for u = ds
      for v = ds
        common = gcd2 (u, v);
        lcm = divmod2 (clmul (u, v), common);
        both = intersect (multiples (u, n), multiples (v, n));
        ok = ok && isequal (both, multiples (lcm, n));
        ok = ok && isequal (sumset (multiples (u, n), multiples (v, n)), multiples (common, n));
      end
    end
  end
  require ('lcm for the intersection, gcd for the sum, every pair, n = 7, 9', ok);
  require ('reversing every word of 1011 gives the code of 1101', isequal (sort (reverse (a, 7)), b));
  same ('distances of the two ternary cyclic (4,2) codes', ...
        [min_weight3([1, 0, 1], 4), min_weight3([2, 0, 1], 4)], '2 2');
  golay = bin2dec ('101011100011');
  rev = reciprocal (golay);
  same ('(x + 1) times both factors of degree 11', poly (clmul (3, clmul (golay, rev))), ...
        ['1', repmat('0', 1, 22), '1']);
  same ('the second factor', poly (rev), '110001110101');
  require ('neither has a factor of degree 5 or less', is_irreducible (golay) && is_irreducible (rev));
  words = multiples (golay, 23);
  same ('words of the length-23 code', numel (words), '4096');
  same ('their weights', weight_counts (words, 23), ...
        '0:1 7:253 8:506 11:1288 12:1288 15:506 16:253 23:1');
end

printf ('Chapter 47, "Cyclic Codes and Generator Polynomials": computed value, then the value in the chapter\n');
check_opening ();
check_shift ();
check_ideals ();
check_generator ();
check_matrix ();
check_parity ();
check_systematic ();
check_hamming ();
check_worked ();
check_exercises ();
printf ('\nAll chapter 47 numbers reproduced.\n');
