function tf = istril(A)
%ISTRIL  True for a lower triangular matrix (mrt library).
tf = ismatrix(A) && ~any(any(triu(A, 1)));
end
