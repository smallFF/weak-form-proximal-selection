function [Theta, Charset] = getLibrary(X, maxDegree, saved_index_initial, saved_index_after_remove)
%GETLIBRARY Construct a polynomial feature library up to MAXDEGREE.

if nargin < 3
    saved_index_initial = [];
end
if nargin < 4
    saved_index_after_remove = [];
end

len     = size(X, 1);
dim     = size(X, 2);
D       = maxDegree;

% Enumerate multisets over the constant and state-variable indices.
max_k   = D;
n       = dim;
N       = (n+1)^max_k;
mat     = zeros(max_k, N);
num     = libpointer('double',1);
k       = 1;
temp    = zeros(max_k, 1);
mat     = backTrack(n, N, mat, num, temp, k, max_k);
for i = 1:N
    mat(:, i) = sort(mat(:, i));
end
mat = unique(mat', 'rows')';
N       = size(mat, 2);

var     = cell(1, n+1);
for i = 1:n+1
   if i == 1
       var{i} = '1';
   else
       var{i} = ['x', num2str(i-1)]; 
   end
end

Theta = ones(len, N);
for i = 1:N
   for j = 1:max_k
       ind = mat(j, i);
       if ind ~= 1
           Theta(:, i) = Theta(:, i).*X(:,ind-1);
       end
   end
end

Charset = cell(N, 1);
for i = 1:N
   if sum(mat(:, i)) == max_k
      Charset{i} = '1'; 
   else
      term_parts = cell(1, max_k);
      part_count = 0;
      for j = 1:max_k
         ind = mat(j, i);
         if ind ~= 1
            part_count = part_count + 1;
            term_parts{part_count} = var{ind};
         end
      end
      Charset{i} = strjoin(term_parts(1:part_count), '');
   end
end
if ~isempty(saved_index_initial)
    Theta = Theta(:, saved_index_initial);
    Charset = Charset(saved_index_initial);
end
if ~isempty(saved_index_after_remove)
    Theta = Theta(:, saved_index_after_remove);
    Charset = Charset(saved_index_after_remove); 
end


