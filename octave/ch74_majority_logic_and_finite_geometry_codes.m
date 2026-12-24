% Reproduce the numbers in chapter 74 of Error Correction Coding,
% "Majority Logic and Finite-Geometry Codes".
%
%     octave --no-window-system --norc --quiet octave/ch74_majority_logic_and_finite_geometry_codes.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge packages. It is the Octave twin of
% python/ch74_majority_logic_and_finite_geometry_codes.py and prints the same lines, which
% tools/compare-routes.sh checks.
%
% A word is a row of zeros and ones whose column i+1 is position i, and a family of checks is a matrix with
% one check to a row.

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
  show (label, truth (value), 'True');
end

function s = truth (value)
  names = {'False', 'True'};
  s = names{1 + (value != 0)};
end

function head (title)
  printf ('== %s\n', title);
end

function s = listed (values)
  s = sprintf (',%d', values);
  s = s(2:end);
end

% A list as Python prints it.
function s = bracketed (values)
  s = ['[', strrep(listed (values), ',', ', '), ']'];
end

function p = positions_of (word)
  p = find (word) - 1;
end

function s = sets (m)
  parts = cell (1, rows (m));
  for i = 1:rows (m)
    parts{i} = listed (positions_of (m(i,:)));
  end
  s = strjoin (parts, ' | ');
end

function w = word_of (positions, n)
  w = zeros (1, n);
  w(positions + 1) = 1;
end

function m = shifts (base, n)
  m = zeros (n, n);
  for s = 0:n-1
    m(s+1, mod (base + s, n) + 1) = 1;
  end
end

% Row reduction over GF(2): the nonzero rows of the reduced form and their pivot columns.
function [m, pivots] = reduce (m)
  pivots = [];
  r = 0;
  for c = 1:columns (m)
    at = find (m(r+1:end, c), 1);
    if (isempty (at))
      continue;
    end
    r += 1;
    m([r, at+r-1], :) = m([at+r-1, r], :);
    others = find (m(:, c));
    others(others == r) = [];
    m(others, :) = mod (m(others, :) + m(r, :), 2);
    pivots(end+1) = c;
    if (r == rows (m))
      break;
    end
  end
  m = m(1:r, :);
end

function r = rank_of (m)
  r = numel (reduce (m)(:, 1));
end

% A basis of the words that satisfy every check.
function b = null_space (checks)
  n = columns (checks);
  [m, pivots] = reduce (checks);
  free = setdiff (1:n, pivots);
  b = zeros (numel (free), n);
  for i = 1:numel (free)
    b(i, free(i)) = 1;
    b(i, pivots) = m(:, free(i))';
  end
end

function w = span (basis)
  w = zeros (1, columns (basis));
  for i = 1:rows (basis)
    w = [w; mod(w + basis(i,:), 2)];
  end
end

function d = least_weight (words)
  weights = sum (words, 2);
  d = min (weights(weights > 0));
end

% True when every check holds the target positions and no other position lies in two of them.
function ok = orthogonal_on (checks, target)
  shared = sum (checks, 1);
  others = setdiff (1:columns (checks), target + 1);
  ok = all (all (checks(:, target + 1))) && max (shared(others)) <= 1;
end

function m = holding (checks, p)
  m = checks(checks(:, p+1) == 1, :);
end

function f = failures (checks, word)
  f = mod (checks * word', 2)';
end

function v = votes (checks, word)
  v = failures (checks, word) * checks;
end

function word = parallel_vote (checks, word, j)
  word = mod (word + (2 * votes (checks, word) > j), 2);
end

% Positions 0, 1, ... in turn, each correction made before the next vote.
function word = serial_vote (checks, word, j)
  for p = 0:columns (checks)-1
    if (2 * sum (failures (holding (checks, p), word)) > j)
      word(p+1) = 1 - word(p+1);
    end
  end
end

function m = patterns (n, weight)
  if (weight == 0)
    m = zeros (1, n);
    return;
  end
  at = nchoosek (0:n-1, weight);
  m = zeros (rows (at), n);
  for i = 1:rows (at)
    m(i, at(i,:) + 1) = 1;
  end
end

% True when the differences of distinct elements meet every nonzero residue once.
function ok = is_perfect (base, n)
  d = mod (base' - base, n);
  d = sort (d(! eye (numel (base))))';
  ok = isequal (d, 1:n-1);
end

function out = powers (m, poly)
  out = zeros (1, 2^m - 1);
  v = 1;
  for i = 1:2^m - 1
    out(i) = v;
    v = 2 * v;
    if (v >= 2^m)
      v = bitxor (v, poly);
    end
  end
end

% Exponents of the points 1 + t * x^4 over the q values t of the subfield.
function line = line_missing_origin (power, q)
  n = numel (power);
  at = [0, power(mod((q + 1) * (0:q-2) + 4, n) + 1)];
  line = zeros (1, q);
  for i = 1:q
    line(i) = find (power == bitxor (1, at(i))) - 1;
  end
  line = sort (line);
end

function c = field_product (a, b, power)
  if (a == 0 || b == 0)
    c = 0;
  else
    c = power(mod(find (power == a) + find (power == b) - 2, numel (power)) + 1);
  end
end

function out = two_step (checks, word)
  f = failures (checks, word);
  s = [f(1) + f(2) > 1, f(2) + f(3) > 1];
  out = [f, s, sum(s) > 1];
end

function p = word_error (good, x)
  w = 0:numel (good) - 1;
  p = 1 - sum (good .* x.^w .* (1 - x).^(15 - w));
end

here = fileparts (mfilename ('fullpath'));
data = fullfile (here, '..', 'data', 'ch74');

% ------------------------------------------------------------------------------------
head ('Votes on one bit');
C7 = shifts ([0 2 3], 7);
ON0 = holding (C7, 0);
show ('checks on position 0 of the (7,3) code', sets (ON0), '0,2,3 | 0,4,6 | 0,1,5');
show_true ('orthogonal on position 0', orthogonal_on (ON0, 0));
CODE7 = span (null_space (C7));
show_int ('codewords of the (7,3) code', rows (CODE7), 8);
show_int ('its minimum distance', least_weight (CODE7), 4);
cases = {0, '1,1,1'; [0 2], '0,1,1'; [1 2], '1,0,1'};
for i = 1:3
  show (['checks that fail with errors at ', listed(cases{i,1})], ...
        listed (failures (ON0, word_of (cases{i,1}, 7))), cases{i,2});
end
right = 0;
for e = patterns (7, 1)'
  right += ! any (parallel_vote (C7, e', 3));
end
show_int ('single errors corrected', right, 7);
wrong = 0;
for e = patterns (7, 2)'
  wrong += (sum (failures (ON0, e')) >= 2) != e(1);
end
show_int ('double errors that give a wrong verdict on position 0', wrong, 12);
show_int ('double errors in all', rows (patterns (7, 2)), 21);

% ------------------------------------------------------------------------------------
head ('Orthogonal checks');
B15 = shifts ([0 1 3 7], 15);
ON0 = holding (B15, 0);
show ('checks on position 0 of the (15,7) code', sets (ON0), '0,1,3,7 | 0,8,9,11 | 0,4,12,13 | 0,2,6,14');
show_true ('orthogonal on position 0', orthogonal_on (ON0, 0));
show ('positions in none of the four', listed (find (! any (ON0, 1)) - 1), '5,10');
ROWS15 = reduce (B15);
CODE15 = span (null_space (B15));
DUAL15 = span (ROWS15);
show_int ('rank of the fifteen checks', rows (ROWS15), 8);
show_int ('codewords', rows (CODE15), 128);
show_int ('minimum distance', least_weight (CODE15), 5);
show_int ('minimum distance of the dual code', least_weight (DUAL15), 4);
G15 = word_of ([0 4 6 7 8], 15);
degrees = max (CODE15 .* (0:14), [], 2);
nonzero = any (CODE15, 2);
low = nonzero & degrees == min (degrees(nonzero)) & CODE15(:,1) == 1;
show_true ('the generator polynomial x^8+x^7+x^6+x^4+1 is a codeword of lowest degree', ...
           min (degrees(nonzero)) == 8 && isequal (CODE15(low,:), G15));
SIMPLEX = span (reduce (1 - C7));
SIMPLEX = SIMPLEX(any (SIMPLEX, 2), :);
show_int ('nonzero words of the dual of the (7,4) code', rows (SIMPLEX), 7);
show ('their weights', bracketed (unique (sum (SIMPLEX, 2))), '[4]');
meet = SIMPLEX * SIMPLEX';
show ('positions shared by two of them', bracketed (unique (meet(! eye (7)))), '[2]');
show ('bound (n-1)/(d''-1) for the (7,3), (15,7) and (7,4) codes', ...
      listed (floor ([6/2, 14/3, 6/3])), '3,4,2');

% ------------------------------------------------------------------------------------
head ('Difference sets');
cases = {[0 2 3], 7, 4, 3, 4; ...
         [0 1 3 9], 13, 12, 1, 13; ...
         [0 1 4 14 16], 21, 10, 11, 6; ...
         [0 1 3 8 12 18], 31, 30, 1, 31; ...
         [0 1 3 7 15 31 36 54 63], 73, 28, 45, 10};
for i = 1:rows (cases)
  [base, n, r, k, d] = cases{i,:};
  show_true (sprintf ('%s is a perfect difference set modulo %d', listed (base), n), is_perfect (base, n));
  checks = shifts (base, n);
  ok = true;
  for p = 0:n-1
    ok = ok && orthogonal_on (holding (checks, p), p);
  end
  show_true ('  every position has orthogonal checks', ok);
  got = rank_of (checks);
  show ('  rank and k', listed ([got, n - got]), listed ([r, k]));
  if (k > 1)
    oval = word_of (mod (-base, n), n);
    found = 0;
    for p = find (! oval)
      w = oval;
      w(p) = 1;
      found += ! any (failures (checks, w));
    end
    show_int ('  codewords of weight l+1 made of the negated set and one more position', found, 1);
    show_int ('  distance, from d >= l+1 and that word', numel (base) + 1, d);
  else
    show_true ('  the word of all ones is the nonzero codeword', ! any (failures (checks, ones (1, n))));
  end
end
D21 = shifts ([0 1 4 14 16], 21);
CODE21 = span (null_space (D21));
show_int ('least weight over all codewords of the (21,11) code', least_weight (CODE21), 6);
meet = D21 * D21';
show ('positions shared by two shifts modulo 21', bracketed (unique (meet(! eye (21)))), '[1]');
show_true ('0,1,4,6 is a perfect difference set modulo 13', is_perfect ([0 1 4 6], 13));
show_int ('rank of its shifts', rank_of (shifts ([0 1 4 6], 13)), 12);

% ------------------------------------------------------------------------------------
head ('Lines of a plane');
POWER16 = powers (4, 19);
show ('powers of alpha 4 and 7', listed (POWER16([5 8])), '3,11');
show ('the line of the points 1 + t alpha^4', listed (line_missing_origin (POWER16, 4)), '0,1,3,7');
SUB4 = [0, 1, POWER16([6 11])];
LINES16 = zeros (0, 16);
for a = 0:15
  for b = 1:15
    row = zeros (1, 16);
    for t = SUB4
      row(bitxor (a, field_product (t, b, POWER16)) + 1) = 1;
    end
    LINES16(end+1,:) = row;
  end
end
LINES16 = unique (LINES16, 'rows');
show_int ('lines of EG(2,4)', rows (LINES16), 20);
show ('lines through each point', bracketed (unique (sum (LINES16, 1))), '[5]');
AWAY = LINES16(LINES16(:,1) == 0, :);
show_int ('lines that miss the origin', rows (AWAY), 15);
show_true ('they are the fifteen shifts of 0,1,3,7', isequal (sortrows (AWAY(:, POWER16 + 1)), sortrows (B15)));
cases = {2, 19, 15, 7, 5; 3, 67, 63, 37, 9; 4, 285, 255, 175, 17};
for i = 1:3
  [s, poly, n, k, d] = cases{i,:};
  q = 2^s;
  base = line_missing_origin (powers (2 * s, poly), q);
  checks = shifts (base, n);
  on0 = holding (checks, 0);
  show (sprintf ('EG(2,%d): points on a line and checks on position 0', q), ...
        listed ([numel(base), rows(on0)]), listed ([q, q]));
  show_true ('  orthogonal on position 0', orthogonal_on (on0, 0));
  show ('  n and k', listed ([n, n - rank_of(checks)]), listed ([n, k]));
  word = word_of ((q - 1) * (0:q), n);
  show ('  the multiples of q-1 are a codeword of weight q+1', ...
        sprintf ('[%s, %d]', truth (! any (failures (checks, word))), sum (word)), sprintf ('[True, %d]', d));
end
show ('lines of EG(2,3), through a point, missing the origin', listed ([3 * 8 / 2, 8 / 2, 12 - 4]), '12,4,8');
stated = {'8,8', '24,24', '48,48'};
primes_used = [3 5 7];
for i = 1:3
  % the line u x + v y = 1 misses the origin, and each (u, v) other than (0, 0) gives one such line
  q = primes_used(i);
  [y, x] = meshgrid (0:q-1, 0:q-1);
  checks = zeros (q * q - 1, q * q - 1);
  for uv = 1:q*q-1
    on = mod (floor (uv / q) * x + mod (uv, q) * y, q) == 1;
    checks(uv, (q * x + y)(on)) = 1;
  end
  show (sprintf ('EG(2,%d): lines missing the origin and their rank', q), listed ([rows(checks), rank_of(checks)]), stated{i});
end

% ------------------------------------------------------------------------------------
head ('Projective planes');
show ('lines of the Fano plane', sets (C7), '0,2,3 | 1,3,4 | 2,4,5 | 3,5,6 | 0,4,6 | 0,1,5 | 1,2,6');
meet = C7 * C7';
show ('two lines share one point', bracketed (unique (meet(! eye (7)))), '[1]');
POWER64 = powers (6, 67);
SUB64 = [0, 1, POWER64([22 43])];
line = [];
for a = SUB64
  for b = SUB64
    if (a != 0 || b != 0)
      v = bitxor (a, field_product (b, 2, POWER64));
      line(end+1) = mod (find (POWER64 == v) - 1, 21);
    end
  end
end
line = unique (line);
show ('the line of PG(2,4) through the points 0 and 1', listed (line), '0,1,6,8,18');
show_true ('it is a perfect difference set modulo 21', is_perfect (line, 21));
show_int ('rank of its shifts', rank_of (shifts (line, 21)), 10);

% ------------------------------------------------------------------------------------
head ('Two steps');
ABC = [word_of([0 1 3 6], 7); word_of([0 1 2 4], 7); word_of([0 2 5 6], 7)];
HAMMING = span (null_space (SIMPLEX));
show ('codewords and distance of the (7,4) code', listed ([rows(HAMMING), least_weight(HAMMING)]), '16,3');
show_true ('the three checks are words of its dual', all (ismember (ABC, SIMPLEX, 'rows')));
show_true ('A and B orthogonal on 0,1', orthogonal_on (ABC(1:2,:), [0 1]));
show_true ('B and C orthogonal on 0,2', orthogonal_on (ABC(2:3,:), [0 2]));
show ('error at 0', listed (two_step (ABC, word_of (0, 7))), '1,1,1,1,1,1');
show ('error at 1', listed (two_step (ABC, word_of (1, 7))), '1,1,0,1,0,0');
right = 0;
for e = [zeros(1, 7); patterns(7, 1)]'
  right += two_step (ABC, e')(end) == e(1);
end
show_int ('no error or one error, verdicts on position 0 that are right', right, 8);

% ------------------------------------------------------------------------------------
head ('What the vote leaves uncorrected');
PAR = zeros (1, 6);
SER = zeros (1, 6);
for w = 0:5
  for e = patterns (15, w)'
    PAR(w+1) += ! any (parallel_vote (B15, e', 4));
    SER(w+1) += ! any (serial_vote (B15, e', 4));
  end
end
show ('patterns of weight 0 to 5 that the parallel vote corrects', listed (PAR), '1,15,105,0,0,0');
show ('patterns that the serial vote corrects, positions 0 upward', listed (SER), '1,15,105,68,38,2');
show_int ('patterns of three errors', nchoosek (15, 3), 455);
least = Inf (1, 256);
count = zeros (1, 256);
place = zeros (455, 1);
for w = 0:3
  e = patterns (15, w);
  at = mod (e * ROWS15', 2) * 2.^(0:7)' + 1;
  for a = at'
    least(a) = min (least(a), w);
    count(a) += 1;
  end
  if (w == 3)
    place = at;
    triples = e;
  end
end
show_int ('syndromes met by patterns of weight up to 3', sum (count > 0), 256);
LEAD = [sum(least == 0), sum(least == 1), sum(least == 2), sum(least == 3)];
show ('coset leaders by weight', listed (LEAD), '1,15,105,135');
alone = find (least(place) == 3 & count(place) == 1);
show_int ('three-error patterns lighter than every other word of their coset', numel (alone), 65);
first = triples(alone(1), :);
show ('one of them', listed (positions_of (first)), '0,1,3');
show ('  votes on positions 0 to 14', listed (votes (B15, first)), '4,4,3,4,3,2,2,1,2,3,2,2,3,2,3');
show ('  errors after the parallel vote', listed (positions_of (parallel_vote (B15, first, 4))), '2,4,9,12,14');
show_int ('  number of errors after the serial vote', sum (serial_vote (B15, first, 4)), 0);

% the (15,5) code, checks from the zeros alpha, alpha^3 and alpha^5
ZERO_ROWS = zeros (0, 15);
for z = [1 3 5]
  for b = 1:4
    ZERO_ROWS(end+1,:) = bitget (POWER16(mod (z * (0:14), 15) + 1), b);
  end
end
ROWS5 = reduce (ZERO_ROWS);
show ('the (15,5) code: k, d and distance of the dual', ...
      listed ([15 - rows(ROWS5), least_weight(span (null_space (ZERO_ROWS))), least_weight(span (ROWS5))]), '5,7,4');

head ('Word errors');
cases = {0.01, '4.158e-04,3.552e-04,2.961e-04'};
for i = 1:rows (cases)
  p = cases{i,1};
  show (sprintf ('word error at p=%.2f, parallel, serial, complete', p), ...
        sprintf ('%.3e,%.3e,%.3e', word_error (PAR, p), word_error (SER, p), word_error (LEAD, p)), cases{i,2});
end
show ('three-error patterns left, parallel, serial, complete', listed ([455, 455 - 68, 455 - 135]), '455,387,320');

% ------------------------------------------------------------------------------------
head ('Gates');
show ('parallel by hand: checks, votes, corrections, sum', listed ([45, 15 * 7, 15, 45 + 105 + 15]), '45,105,15,165');
show_int ('levels by hand', 2 + 3 + 1, 6);
show_int ('serial by hand: 4 x 3 + 7 + 1', 12 + 7 + 1, 20);
GATES = jsondecode (fileread (fullfile (data, 'majority_gates.json'))).designs;
cases = {'majority15_parallel', '165,6,0'; 'majority15_data', '98,6,0'; 'majority15_serial', '65,8,15'; 'table15_parallel', '427,11,0'};
for i = 1:rows (cases)
  row = GATES.(cases{i,1});
  show ([cases{i,1}, ': two-input gates, depth, flip-flops'], ...
        listed ([row.two_input, row.depth, row.flip_flops]), cases{i,2});
end
show_int ('three gates for each of fifteen multiplexers', 65 - 20, 45);
show ('ratio of the parallel counts', sprintf ('%.1f', 427 / 165), '2.6');
HSIAO = jsondecode (fileread (fullfile (here, '..', 'data', 'ch30', 'secded72_gates.json'))).codes;
if (iscell (HSIAO))
  row = HSIAO{1}.decoder_whole_flag0;
else
  row = HSIAO(1).decoder_whole_flag0;
end
show ('Hsiao (72,64) decoder: two-input gates and levels to the data', listed ([row.two_input, row.data_depth]), '550,9');
show ('gates for each data bit, (15,7) data outputs and (72,64)', sprintf ('%.1f,%.1f', 98 / 7, 550 / 64), '14.0,8.6');
SIM = jsondecode (fileread (fullfile (data, 'majority_sim.json')));
T = SIM.totals;
show ('words simulated with up to two errors', bracketed ([T.words, 128 * 121]), '[15488, 15488]');
show ('wrong outputs', bracketed ([T.wrong_parallel, T.wrong_serial, T.wrong_table]), '[0, 0, 0]');
show ('words simulated with three errors', bracketed ([T.triples, 128 * 455]), '[58240, 58240]');
show ('of them corrected', bracketed ([T.right_parallel, T.right_serial, T.right_table]), '[0, 8704, 0]');
caught = true;
for i = 1:numel (SIM.faults)
  w = SIM.faults(i).wrong;
  caught = caught && w.parallel + w.serial + w.table > 0;
end
show ('planted faults, each caught', sprintf ('[%d, %s]', numel (SIM.faults), truth (caught)), '[7, True]');

% ------------------------------------------------------------------------------------
head ('Worked examples and exercises');
show_true ('a codeword', ismember (G15, CODE15, 'rows'));
received = mod (G15 + word_of ([4 11], 15), 2);
show ('received word, ones at', listed (positions_of (received)), '0,6,7,8,11');
show ('failed checks', listed (find (failures (B15, received)) - 1), '1,3,8,10,11,12');
show ('votes on positions 0 to 14', listed (votes (B15, received)), '2,1,2,2,3,0,1,0,2,1,2,3,2,2,1');
show_true ('the vote returns the codeword', isequal (parallel_vote (B15, received, 4), G15));
show_int ('errors at 1 and 2, failed checks on position 0', votes (B15, word_of ([1 2], 15))(1), 2);
h = word_of ([0 2 3], 7);
show_true ('the word 1011000 is in the (7,4) code', ismember (h, HAMMING, 'rows'));
show ('  two steps on 0011000', listed (two_step (ABC, mod (h + word_of (0, 7), 2))), '1,1,1,1,1,1');
show ('  two steps on 1001000', listed (two_step (ABC, mod (h + word_of (2, 7), 2))), '0,1,1,0,1,0');
TRIPLES = zeros (0, 15);
for i = 1:14
  j = find (POWER16 == bitxor (POWER16(i+1), 1)) - 1;
  if (i < j)
    TRIPLES(end+1,:) = word_of ([0 i j], 15);
  end
end
show ('checks on position 0 of the (15,4) simplex code', sets (TRIPLES), ...
      '0,1,4 | 0,2,8 | 0,3,14 | 0,5,10 | 0,6,13 | 0,7,9 | 0,11,12');
show_true ('  orthogonal on position 0', orthogonal_on (TRIPLES, 0));
every = zeros (0, 15);
for i = 1:7
  every = [every; shifts(positions_of (TRIPLES(i,:)), 15)];
end
SIMPLEX15 = span (null_space (every));
show ('  codewords and distance', listed ([rows(SIMPLEX15), least_weight(SIMPLEX15)]), '16,8');
GOLAY = zeros (12, 23);
for i = 1:12
  GOLAY(i, [0 2 4 5 6 10 11] + i) = 1;
end
GOLAY_CODE = span (GOLAY);
show ('the (23,12) Golay code: codewords and distance', listed ([rows(GOLAY_CODE), least_weight(GOLAY_CODE)]), '4096,7');
show ('distance of its dual and the bound on J', listed ([least_weight(span (null_space (GOLAY))), floor(22 / 7)]), '8,3');
show ('gates for the checks of the (21,11) code, parallel and serial', listed ([21 * 4, 5 * 4]), '84,20');

printf ('All chapter 74 numbers reproduced.\n');
