function s = num_tex(v)
% Formatea un número en notación científica para LaTeX: 1.23\times10^{-4}
    if v == 0
        s = '$0$';
        return;
    end
    ex = floor(log10(abs(v)));
    s = sprintf('$%.2f\\times10^{%d}$', v/10^ex, ex);
end
