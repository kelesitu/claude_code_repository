function tf = istriu(A)
%ISTRIU  True for an upper triangular matrix (mrt library).
tf = ismatrix(A) && ~any(any(tril(A, -1)));
end
