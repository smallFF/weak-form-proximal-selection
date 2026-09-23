function [Xi, T] = getXi_SINDy(Theta, DX, Charset, threshold)
n = size(DX, 2);
% Xi = zeros(m, n);

% if isscalar(threshold)
%    threshold = ones(n, 1)*threshold; 
% end
% diag_L2_norm = L2_norm(Theta);
% Theta = Theta / diag_L2_norm;

Xi =Theta \ DX;

for k=1:10
    smallinds = (abs(Xi)<threshold);   
    Xi(smallinds)=0;                
    for ind = 1:n                 
        biginds = ~smallinds(:,ind);
        Xi(biginds,ind) = Theta(:,biginds)\DX(:,ind); 
    end
end

% Xi = diag_L2_norm \ Xi;
% Xi(abs(Xi)<threshold) = 0;

if isempty(Charset)
    % If Charset is not provided, create dummy names or skip table creation
    % Or just return empty table if not needed
    T = table();
else
    No = (1:length(Charset))';
    Structures = Charset;
    % Coefficients can be a matrix, table doesn't handle matrix column well unless specified
    % Usually SINDy returns one table per variable or just coefficients
    % Here we assume Coefficients is a column or we skip table if matrix
    
    if size(Xi, 2) == 1
        Coefficients = Xi;
        T = table(No, Structures, Coefficients);
    else
        % If multi-dimensional, skip table or adapt
        T = table();
    end
end

