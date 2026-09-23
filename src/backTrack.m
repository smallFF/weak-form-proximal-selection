function mat = backTrack(n, N, mat, num, temp, k, max_k)
%BACKTRACK Enumerate library index tuples recursively for GETLIBRARY.
if num.value > N
    return;
end
if k == max_k+1
    mat(:, num.value) = temp;
    num.value = num.value + 1;
else
    for i = 1:n+1
       temp(k) = i;
       mat = backTrack(n, N, mat, num, temp, k+1, max_k);
    end
end
end
