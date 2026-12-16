function tf = isbanded(A, lower, upper)
%ISBANDED  True if the nonzeros of A lie within the given bands (mrt library).
if ~ismatrix(A)
    tf = false;
    return;
end
tf = ~any(any(tril(A, -lower - 1))) && ~any(any(triu(A, upper + 1)));
end
