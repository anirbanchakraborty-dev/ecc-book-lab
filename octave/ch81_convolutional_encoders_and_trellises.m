% Reproduce the numbers in chapter 81 of Error Correction Coding,
% "Convolutional Encoders and Trellises".
%
%     octave --no-window-system --norc --quiet octave/ch81_convolutional_encoders_and_trellises.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge packages. It is the Octave twin of
% python/ch81_convolutional_encoders_and_trellises.py and prints the same lines, which
% tools/compare-routes.sh checks. Sequences are columns with time 0 first, and a generator is a row of
% bits with the coefficient of D^0 first. Products and quotients come from the function filter over the
% integers, reduced modulo 2. The lengths used keep every integer exact.

1;

function show (label, value, stated)
  if (strcmp (value, stated))
    printf ('%s: %s (chapter: %s) ok\n', label, value, stated);
  else
    printf ('%s: %s (chapter: %s) DIFFERS\n', label, value, stated);
    exit (1);
  end
end

function show_int (label, value, stated)
  show (label, sprintf ('%d', value), sprintf ('%d', stated));
end

function show_true (label, value)
  names = {'False', 'True'};
  show (label, names{(value != 0) + 1}, 'True');
end

function show_pair (label, count, flag, stated)
  names = {'False', 'True'};
  show (label, sprintf ('(%d, %s)', count, names{(flag != 0) + 1}), sprintf ('(%d, True)', stated));
end

function head (title)
  printf ('== %s\n', title);
end

function text = listed (values)
  text = strjoin (arrayfun (@(v) sprintf ('%d', v), values, 'UniformOutput', false), ', ');
end

function text = word (values)
  text = sprintf ('%d', values);
end

function v = bits (text)
  v = double (text(:)' == '1');
end

function g = mask (octal, m)
  g = bits (dec2bin (base2dec (octal, 8), m + 1));
end

function text = to_octal (g)
  text = dec2base (bin2dec (word (g)), 8);
end

function y = times (u, g)
  y = mod (filter (g, 1, u), 2);
end

function y = over (u, p, q)
  y = mod (filter (p, q, u), 2);
end

function text = spaced (a, b)
  text = strjoin (arrayfun (@(x, y) sprintf ('%d%d', x, y), a(:)', b(:)', 'UniformOutput', false), ' ');
end

function u = messages (n)
  u = double (dec2bin (0:2^n-1, n) == '1')';
end

function [a, b] = forward (u, g1, g2)
  a = times (u, g1);
  b = times (u, g2);
end

function [a, b, w] = back (u, g1, g2, tail)
  % the register input w is u divided by g1, with zeros in the tail
  w = [over(u, 1, g1); zeros(tail, columns (u))];
  a = times (w, g1);
  b = times (w, g2);
end

function [paths, ones1, ones2] = first_returns (g1, g2, top)
  % numbers of paths by state and weight, the state being its m bits read as a number, newest first
  m = numel (g1) - 1;
  size1 = 2^m;
  t1 = zeros (size1, 2);
  t2 = t1;
  next = t1;
  for s = 0:size1-1
    old = bitget (s, m:-1:1);
    for bit = 0:1
      t1(s+1, bit+1) = mod ([bit, old] * g1', 2);
      t2(s+1, bit+1) = mod ([bit, old] * g2', 2);
      next(s+1, bit+1) = bit * 2^(m-1) + floor (s / 2);
    end
  end
  total = zeros (3, top + 1);
  live = zeros (size1, top + 1, 3);
  w = t1(1, 2) + t2(1, 2);
  live(next(1, 2) + 1, w + 1, :) = [1, 1, t1(1, 2)];
  while (any (live(:)))
    after = zeros (size (live));
    for s = 1:size1
      here = reshape (live(s, :, :), top + 1, 3)';
      if (! any (here(:)))
        continue;
      end
      for bit = 1:2
        w = t1(s, bit) + t2(s, bit);
        new = here;
        new(2, :) += (bit - 1) * here(1, :);
        new(3, :) += t1(s, bit) * here(1, :);
        new = [zeros(3, w), new(:, 1:top+1-w)];
        if (next(s, bit) == 0)
          total += new;
        else
          after(next(s, bit) + 1, :, :) += reshape (new', 1, top + 1, 3);
        end
      end
    end
    live = after;
  end
  paths = total(1, :);
  ones1 = total(2, :);
  ones2 = total(3, :);
end

function r = remainder (u, q)
  % rows of u hold polynomials, highest power first
  n = columns (u);
  d = numel (q) - 1;
  for j = 1:n-d
    u(:, j:j+d) = mod (u(:, j:j+d) + u(:, j) * q, 2);
  end
  r = u(:, n-d+1:n);
end

function yes = coprime (p, q)
  % p and q, highest power first, with q not zero
  while (any (q))
    q = q(find (q, 1):end);
    if (numel (q) == 1)
      yes = true;
      return;
    end
    p = [zeros(1, max (0, numel (q) - numel (p))), p];
    r = remainder (p, q);
    p = q;
    q = r;
  end
  yes = numel (p) == 1;
end

function y = observer (u, p, q)
  m = numel (q) - 1;
  r = zeros (m + 1, columns (u));
  y = zeros (size (u));
  for t = 1:rows (u)
    y(t, :) = mod (p(1) * u(t, :) + r(1, :), 2);
    new = r;
    for i = 1:m
      new(i, :) = mod (r(i+1, :) + p(i+1) * u(t, :) + q(i+1) * y(t, :), 2);
    end
    r = new;
  end
end

function text = weights (list)
  parts = {};
  for w = unique (list(:))'
    parts{end+1} = sprintf ('%d:%d', w, sum (list(:) == w));
  end
  text = strjoin (parts, ', ');
end

five = bits ('101');
seven = bits ('111');
g171 = mask ('171', 6);
g133 = mask ('133', 6);
codes = {five, seven; g171, g133};
names = {'5 and 7', '171 and 133'};

head ('A Message Through Two Flip-Flops');
u = bits ('101100')';
[a, b] = forward (u, five, seven);
show ('output pairs for 1011 and two zeros', spaced (a, b), '11 01 00 10 10 11');
past = [0; u];
states = [past(2:7), past(1:6)];
show_int ('last state', states(6, :) * [2; 1], 0);
show ('states after each tick', strjoin (cellstr (char (states + '0'))', ', '), '10, 01, 10, 11, 01, 00');
show_int ('weight of the output', sum (a + b), 7);
[a, b] = forward (bits ('1000')', five, seven);
show ('response to a single 1', spaced (a, b), '11 01 11 00');

head ('Memory, Rate and Octal');
show ('5 octal, newest bit first', word (mask ('5', 2)), '101');
show ('7 octal, newest bit first', word (mask ('7', 2)), '111');
show ('171 octal, newest bit first', word (g171), '1111001');
show ('133 octal, newest bit first', word (g133), '1011011');
show ('171 octal with the bits reversed', to_octal (fliplr (g171)), '117');
show ('133 octal with the bits reversed', to_octal (fliplr (g133)), '155');
show ('117 octal in hexadecimal', lower (dec2hex (base2dec ('117', 8))), '4f');
show ('155 octal in hexadecimal', lower (dec2hex (base2dec ('155', 8))), '6d');
show ('5 and 7 octal with the bits reversed', ...
      [to_octal(fliplr (five)), ', ', to_octal(fliplr (seven))], '5, 7');
one = [1; zeros(6, 1)];
[a, b] = forward (one, g171, g133);
show ('response of 171 and 133 to a single 1', spaced (a, b), '11 10 11 11 00 01 11');
[a, b] = forward (one, fliplr (g171), fliplr (g133));
show ('response with both masks reversed', spaced (a, b), '11 01 00 11 11 10 11');

head ('Encoding Is Multiplication');
show ('u times 1 + D^2', word (mod (conv (bits ('1011'), five), 2)), '100111');
show ('u times 1 + D + D^2', word (mod (conv (bits ('1011'), seven), 2)), '110001');
% here the circuit is run as a register, tick by tick, and compared with the product
x = messages (8);
ok = true;
for c = 1:2
  m = numel (codes{c, 1}) - 1;
  register = zeros (m, 256);
  [a, b] = forward (x, codes{c, 1}, codes{c, 2});
  for t = 1:8
    window = [x(t, :); register];
    ok = ok && isequal (mod (codes{c, 1} * window, 2), a(t, :));
    ok = ok && isequal (mod (codes{c, 2} * window, 2), b(t, :));
    register = window(1:m, :);
  end
end
show_true ('circuit equals product for all 256 messages of 8 bits, both codes', ok);
x = messages (6);
[a, b] = forward (x, five, seven);
ok = true;
for i = 1:64
  [c, d] = forward (mod (x + x(:, i), 2), five, seven);
  ok = ok && isequal (c, mod (a + a(:, i), 2)) && isequal (d, mod (b + b(:, i), 2));
end
show_true ('sum rule for all 4096 pairs of messages of 6 bits', ok);
[c, d] = forward ([zeros(1, 64); x], five, seven);
show_true ('shift rule for all 64 messages of 6 bits', isequal (c(2:7, :), a) && isequal (d(2:7, :), b));

head ('States, Trellis and Tail');
parts = {};
for s = {'00', '10', '01', '11'}
  for bit = 0:1
    window = [bit, bits(s{1})];
    parts{end+1} = sprintf ('%s/%d:%d%d>%d%d', s{1}, bit, mod (window * five', 2), ...
                            mod (window * seven', 2), window(1), window(2));
  end
end
show ('transitions', strjoin (parts, ' '), ...
      '00/0:00>00 00/1:11>10 10/0:01>01 10/1:10>11 01/0:11>00 01/1:00>10 11/0:10>01 11/1:01>11');
[a, b] = forward ([eye(4); zeros(2, 4)], five, seven);
generator = zeros (4, 12);
generator(:, 1:2:12) = a';
generator(:, 2:2:12) = b';
show ('rows of the terminated generator', strjoin (cellstr (char (generator + '0'))', ', '), ...
      '110111000000, 001101110000, 000011011100, 000000110111');
starts = arrayfun (@(i) find (generator(i, :), 1), 1:4);
independent = 0;
if (all (diff (starts) > 0))
  independent = 4;
end
show_int ('rank of the terminated generator', independent, 4);
profile = arrayfun (@(t) 2^sum ((0:3) < t & t < (0:3) + 3), 0:6);
show ('states of the terminated trellis at times 0 to 6', listed (profile), '1, 2, 4, 4, 4, 2, 1');
x = [zeros(2, 16); messages(4); zeros(2, 16)];
reached = arrayfun (@(t) rows (unique (x(t+1:t+2, :)', 'rows')), 0:6);
show ('states reached by the 16 messages', listed (reached), '1, 2, 4, 4, 4, 2, 1');
[a, b] = forward ([messages(4); zeros(2, 16)], five, seven);
block = weights (sum (a + b));
show ('weights of the 16 words', block, '0:1, 5:4, 6:5, 7:4, 8:1, 10:1');
[a, b] = forward ([messages(5); zeros(2, 32)], five, seven);
w = sum (a + b);
show_int ('least nonzero weight with 5 message bits', min (w(w > 0)), 5);
k = [4, 10, 100, 1000];
rate = @(m) strjoin (arrayfun (@(n) sprintf ('%.4f', n / (2 * (n + m))), k, 'UniformOutput', false), ', ');
show ('rate with memory 2 for 4, 10, 100 and 1000 message bits', rate (2), '0.3333, 0.4167, 0.4902, 0.4990');
show ('rate with memory 6 for 4, 10, 100 and 1000 message bits', rate (6), '0.2000, 0.3125, 0.4717, 0.4970');
k = 1:4999;
show_int ('least message length for a rate loss of at most 1 percent, memory 6', find (600 <= k + 6, 1), 594);

head ('The Recursive Systematic Encoder');
one = [1, zeros(1, 9)];
show ('(1 + D + D^2)/(1 + D^2), 10 terms', word (over (one, seven, five)), '1101010101');
show ('inverse of 1 + D^2, 10 terms', word (over (one, 1, five)), '1010101010');
[a, b, w] = back (bits ('1011')', five, seven, 2);
show ('output pairs for 1011 and two tail bits', spaced (a, b), '11 01 11 11 01 11');
show ('input with its tail', word (a), '101101');
[a, b] = forward (w, five, seven);
show ('feedforward message with the same output', spaced (a, b), '11 01 11 11 01 11');
[a, b] = back (bits ('10000000')', five, seven, 0);
show ('response to a single 1', spaced (a, b), '11 01 00 01 00 01 00 01');
[a, b] = back (bits ('101000')', five, seven, 0);
show ('response to 101', spaced (a, b), '11 01 11 00 00 00');
x = messages (8);
for c = 1:2
  m = numel (codes{c, 1}) - 1;
  [a, b] = forward (x, codes{c, :});
  [p, q] = back (x, codes{c, :}, 0);
  plain = unique ([a; b]', 'rows');
  show_pair (['same sequences of 8 pairs, ', names{c}], rows (plain), ...
             isequal (plain, unique ([p; q]', 'rows')), 256);
  if (c == 1)
    equal = all (a == p & b == q);
  end
  [a, b] = forward ([x; zeros(m, 256)], codes{c, :});
  [p, q] = back (x, codes{c, :}, m);
  plain = unique ([a; b]', 'rows');
  show_pair (['same ended words for 8 message bits, ', names{c}], rows (plain), ...
             isequal (plain, unique ([p; q]', 'rows')), 256);
end
show_int ('messages of 8 bits with different outputs, 5 and 7', sum (! equal), 252);
show ('messages of 8 bits with equal outputs', strjoin (cellstr (char (x(:, equal)' + '0'))', ', '), ...
      '00000000, 00000001, 00000010, 00000011');

head ('Which Messages Give a Finite Response');
x = messages (8)(:, 2:end);
cases = 0;
ok = true;
same = true;
for text = {'101', '111', '1101', '1011'}
  q = bits (text{1});
  divides = ! any (remainder (flipud (x)', fliplr (q)), 2)';
  for p = messages (numel (q))
    p = p';
    y = over (messages (8), p, q);
    same = same && isequal (observer (messages (8), p, q), y);
    if (! any (p) || ! coprime (fliplr (p), fliplr (q)))
      continue;
    end
    y = over ([x; zeros(32, 255)], p, q);
    finite = ! any (y(21:40, :));
    ok = ok && isequal (finite, divides);
    cases += 255;
  end
end
show_pair ('finite response exactly when q divides u, cases tried', cases, ok, 9690);
show_true ('observer form equals p/q for all messages of 8 bits', same);

head ('The Transfer Function');
[paths, ones1, ones2] = first_returns (five, seven, 12);
show ('paths of weight 5 to 12', listed (paths(6:13)), '1, 2, 4, 8, 16, 32, 64, 128');
show ('message ones on them, feedforward', listed (ones1(6:13)), '1, 4, 12, 32, 80, 192, 448, 1024');
cases = {'1100', '11 10 10 11'; '10100', '11 01 00 01 11'; '1010100', '11 01 00 01 00 01 11'};
for c = 1:3
  [a, b] = forward (bits (cases{c, 1})', five, seven);
  show (sprintf ('detour of %s', cases{c, 1}), spaced (a, b), cases{c, 2});
end
show ('message ones on them, recursive', listed (ones2(6:13)), '2, 6, 14, 32, 72, 160, 352, 768');
show_int ('paths of weight below 5', sum (paths(1:5)), 0);
found = zeros (0, 3);
for n = 3:13
  if (n == 3)
    x = 1;
  else
    x = [ones(1, 2^(n-4)); messages(n - 4)(:, 1:2^(n-4)); ones(1, 2^(n-4))];
    if (n == 4)
      x = [1; 1];
    end
  end
  x = x(:, ! any (x(1:end-1, :) + x(2:end, :) == 0, 1));
  [a, b] = forward ([x; zeros(2, columns (x))], five, seven);
  found = [found; sum(a + b, 1)', sum(x, 1)', repmat(n, columns (x), 1)];
end
[key, ~, at] = unique (found, 'rows');
count = accumarray (at, 1);
low = find (key(:, 1) <= 7)';
show ('paths found by listing messages, weight/ones/steps', ...
      strjoin (arrayfun (@(i) sprintf ('%d/%d/%d:%d', key(i, :), count(i)), low, 'UniformOutput', false), ', '), ...
      '5/1/3:1, 6/2/4:1, 6/2/5:1, 7/3/5:1, 7/3/6:2, 7/3/7:1');
ok = true;
for i = 1:rows (key)
  j = key(i, 1) - 5;
  ok = ok && key(i, 2) == j + 1 && count(i) == nchoosek (j, key(i, 3) - 3 - j);
end
show_true ('closed form of the coefficients, steps 3 to 13', ok);
show_int ('paths listed', rows (found), 232);
closed = zeros (7, 31);
closed(1:3, 1) = 1;
for n = 3:6
  total = closed(n, :);
  for i = find (key(:, 3) <= n)'
    v = key(i, 1);
    total += count(i) * [zeros(1, v), closed(n - key(i, 3) + 1, 1:31-v)];
  end
  closed(n + 1, :) = total;
end
at = find (closed(7, :));
show ('weights from the recursion with 6 steps', ...
      strjoin (arrayfun (@(w) sprintf ('%d:%d', w - 1, closed(7, w)), at, 'UniformOutput', false), ', '), ...
      '0:1, 5:4, 6:5, 7:4, 8:1, 10:1');
[a, b] = forward (bits ('100100')', five, seven);
show ('the word of weight 10', spaced (a, b), '11 01 11 11 01 11');

head ('The Code with Generators 171 and 133');
[paths, ones1, ones2] = first_returns (g171, g133, 20);
show ('paths of weight 10 to 20', listed (paths(11:21)), '11, 0, 38, 0, 193, 0, 1331, 0, 7275, 0, 40406');
show_int ('paths of weight below 10', sum (paths(1:10)), 0);
show ('message ones on them, feedforward', listed (ones1(11:2:21)), '36, 211, 1404, 11633, 77433, 502690');
show ('message ones on them, recursive', listed (ones2(11:2:21)), '50, 233, 1334, 10333, 64779, 399202');
show_true ('same counts with both masks reversed', ...
           isequal (first_returns (fliplr (g171), fliplr (g133), 20), paths));
light = {};
for n = 1:12
  x = messages (n);
  x = x(:, x(1, :) == 1 & x(n, :) == 1);
  [a, b] = forward ([x; zeros(6, columns (x))], g171, g133);
  for i = find (sum (a + b, 1) == 10)
    light{end+1} = word (x(:, i));
  end
end
show ('messages of at most 12 bits with weight 10', strjoin (light, ', '), ...
      '1, 11, 111, 1001, 1011, 10101, 11001, 111001, 1100111, 10101001, 1100111001');
show ('their number and their ones', sprintf ('(%d, %d)', numel (light), sum ([light{:}] == '1')), '(11, 36)');
late = 0;
for c = 1:numel (light)
  a = times (bits ([light{c} '000000'])', g171);
  late = late + sum (a(end-5:end));
end
show_int ('ones in the recursive encoder''s tail on the same paths', late, 30);
x = messages (10);
ok = true;
for c = 1:2
  [a, b] = forward ([x; zeros(6, 1024)], codes{c, :});
  odd = mod (sum (codes{c, 1}) + sum (codes{c, 2}), 2);
  ok = ok && isequal (mod (sum (a + b), 2), mod (odd * sum (x), 2));
end
show_true ('parity of the weight, all messages of 10 bits, both codes', ok);

head ('Worked Examples and Exercises');
[a, b] = forward (bits ('110100')', five, seven);
show ('1101 through the feedforward encoder', spaced (a, b), '11 10 10 00 01 11');
show ('sums of the two bits of each pair', word (mod (a + b, 2)), '011010');
[a, b, w] = back (bits ('1101')', five, seven, 2);
show ('1101 through the recursive encoder with its tail', spaced (a, b), '11 10 01 10 11 00');
show ('input with its tail', sprintf ('(''%s'', %d)', word (a), w(5:6)' * [1; 2]), '(''110110'', 0)');
[a, b] = forward (w, five, seven);
show ('feedforward message with the same output', spaced (a, b), '11 10 01 10 11 00');
show ('rate of 4 message bits with 2 tail bits', sprintf ('%.4f', 4 / 12), '0.3333');
show ('mask 1101 and its reverse in octal', ...
      [to_octal(bits ('1101')), ', ', to_octal(fliplr (bits ('1101')))], '15, 13');
show ('mask 1111 and its reverse in octal', ...
      [to_octal(bits ('1111')), ', ', to_octal(fliplr (bits ('1111')))], '17, 17');
[a, b] = forward (bits ('11100')', five, seven);
show ('111 through the feedforward encoder', spaced (a, b), '11 10 01 10 11');
show ('(1 + D^2)/(1 + D + D^2), 10 terms', word (over ([1, zeros(1, 9)], five, seven)), '1110110110');
show ('111 divided by the feedback 111, second output', word (over (bits ('11100000'), five, seven)), '10100000');
k = 1:4999;
show_int ('least message length for a rate of 0.49, memory 6', find (100 * k >= 98 * (k + 6), 1), 294);
at = find (key(:, 1) == 8)';
show ('paths of weight 8 by steps', ...
      strjoin (arrayfun (@(i) sprintf ('%d:%d', key(i, 3), count(i)), at, 'UniformOutput', false), ', '), ...
      '6:1, 7:3, 8:3, 9:1');
show ('paths of weight 3 to 8, generators 2 and 3', ...
      listed (first_returns ([1, 0], [1, 1], 8)(4:9)), '1, 1, 1, 1, 1, 1');
show ('taps of 171 and 133', listed ([sum(g171), sum(g133)]), '5, 5');
printf ('All chapter 81 numbers reproduced.\n');
