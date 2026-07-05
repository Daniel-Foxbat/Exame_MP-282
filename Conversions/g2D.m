function D = g2D(g)
    D = (1+g'*g)*((1+g'*g)*eye(3)+2*(g*g')-2*skew(g));
end