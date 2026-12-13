# Rational sample points of {B>=0}: a uniform grid over a rational box
# around each cell, filtered by an exact sign test of B. Used only to reject
# exponents cheaply; acceptance always needs the exact check.
local averkov_sample_points := proc(cells, B, x, per_cell::posint := 64)
local samples := {}, cell, a, b, k, s;
    for cell in cells do
        a := floor(evalf(cell[1])); b := ceil(evalf(cell[2]));
        if a=b then b := a+1; end if;
        for k from 0 to per_cell do
            s := a+k*(b-a)/per_cell;
            if subs(x=s,B)>=0 then samples := samples union {s}; end if;
        end do;
    end do;
    return [op(samples)];
end proc;

# Chebyshev polynomial T_n(u), expanded, for a rational or polynomial u.
# The ladder keeps (T_k, T_{k+1}) and doubles k bit by bit, using
#   T_{2k} = 2*T_k^2-1,  T_{2k+1} = 2*T_k*T_{k+1}-u,  T_{2k+2} = 2*T_{k+1}^2-1,
# so it needs O(log n) products instead of the n of the three-term recurrence.
local averkov_chebyshev := proc(n::nonnegint, u0)
local u := expand(u0), a := 1, b, bit;
    if n=0 then return 1; end if;
    b := u;
    for bit in ListTools:-Reverse(convert(n,base,2)) do
        if bit=1 then
            a, b := expand(2*a*b-u), expand(2*b^2-1);
        else
            a, b := expand(2*a^2-1), expand(2*a*b-u);
        end if;
    end do;
    return a;
end proc;

# Return original indices needed on {B >= 0}. Before testing i, prefix[i]
# enforces B and every earlier constraint. Suffix enforces only the later
# constraints retained so far. Removing one at a time preserves duplicates'
# joint effect and favors the first representative in the input.
local averkov_active_indices := proc(gens, B, cells, x)
local prefix := table(), charts := table(), suffix := [[-infinity,infinity,false,false]];
local keep := [], i, witnesses;
    prefix[1] := cells;
    for i from 1 to nops(gens) do
        if gens[i] = B then
            prefix[i+1] := prefix[i];
            next;
        end if;
        charts[i] := univariate_sign_chart(gens[i],x);
        prefix[i+1] := univariate_intersect_cells(prefix[i],
                           univariate_select_cells(charts[i],"nonnegative"));
    end do;
    for i from nops(gens) by -1 to 1 do
        if gens[i] = B then next; end if;
        witnesses := univariate_intersect_cells(prefix[i],suffix);
        if univariate_intersect_cells(witnesses,
               univariate_select_cells(charts[i],"negative")) <> [] then
            keep := [i,op(keep)];
            suffix := univariate_intersect_cells(suffix,
                          univariate_select_cells(charts[i],"nonnegative"));
        end if;
    end do;
    return keep;
end proc;

# Return SOS multipliers H such that f-dot_product(H,gens)>0 on {B_poly>=0}.
# Every bound and every accepted exponent is checked by exact sign decisions.
#
# Default multiplier for generator g, with u = (g-gamma)/gamma, delta = eps/gamma:
#   T_N(u)^2/T_N(1+delta)^2, a positive rational times a square.
# At g = gamma the numerator vanishes only for odd N. There is no
# pointwise ordering against the power multiplier on [0,2*gamma].
# Write D = T_N(1+delta). Since |T_N(u)| <= 1 on [-1,1], nonnegative
# generators lower the residual by at most 2*m*gamma/D^2 in total.
# This tends to zero. On the compact subset where all g >= -2*eps,
# f has a positive minimum if that subset is nonempty. Elsewhere some
# g < -2*eps raises the residual by at least
#   2*eps*(T_N(1+2*delta)/D)^2.
# This diverges by T_N(cosh(t)) = cosh(N*t), while f is bounded on B >= 0.
# Hence all sufficiently large N work. -DAVERKOV_POWER selects powers.
local averkov_lemma_7 := proc(x, f, gens0, B_poly, N_guess,
                              {gamma_bisection_steps::nonnegint := 4})
local gens, indices, result, multipliers;
local cells, gamma := 1, eps, g_i, samples, values, bounded, gamma_lo, gamma_mid, i;
local N_top := 1, residual, sample_ok, exact_ok, next_N;
$ifndef AVERKOV_POWER
local lambda;
$endif
$ifdef ENABLE_BINARY_SEARCH_AVKL
local N_bot := 0, N_cur, N_lo, N_hi;
$endif
$ifdef LOG_TIME
    INIT_START_LOG_TIME("averkov_lemma_7")
    try
$endif
    cells := univariate_select_cells(univariate_sign_chart(B_poly,x),"nonnegative");
    if univariate_positive_on_cells(f,cells,x) then
        return map(g_i -> 0, gens0);
    end if;

    # Keep the bound's original representation for the monogenic stage.
    indices := averkov_active_indices(gens0,B_poly,cells,x);
    if indices = [] then
        error "f must be strictly positive on the nonnegative set of the generators";
    end if;
    gens := map(i -> gens0[i], indices);

    # Bound each generator value by 2*gamma on the compact set. The exponent
    # grows with gamma/eps, so after doubling, bisect towards the
    # smallest valid bound; every candidate passes the same exact test.
    bounded := c -> andmap(g_i -> univariate_positive_on_cells(2*c-g_i,cells,x,false),gens);
    for g_i in gens do
        while not univariate_positive_on_cells(2*gamma-g_i,cells,x,false) do
            gamma := 2*gamma;
        end do;
    end do;
    if gamma > 1 then
        gamma_lo := gamma/2;
        for i from 1 to gamma_bisection_steps do
            gamma_mid := (gamma_lo+gamma)/2;
            if bounded(gamma_mid) then gamma := gamma_mid; else gamma_lo := gamma_mid; end if;
        end do;
    end if;
    eps := findEps(x,gens,f,B_poly);
    DEBUG(__FILE__, __LINE__, lprint(">> Exact Averkov gamma, eps",gamma,eps));

$ifndef AVERKOV_POWER
    # lambda(n) = 1/T_n(1+eps/gamma)^2 normalizes the multiplier to 1 at g = -eps.
    lambda := proc(n) option remember; 1/averkov_chebyshev(n,1+eps/gamma)^2 end proc;
$endif

    residual := proc(n)
    local term;
        return expand(f-AVERKOV_EXPR(n));
    end proc;
    # A nonpositive value at a point of {B>=0} rejects n without expanding
    # the residual: [f(s), [g_1(s), ...]] turn each test into rational
    # arithmetic. Passing samples is necessary, not sufficient.
    samples := averkov_sample_points(cells,B_poly,x);
    values := map(s -> [subs(x=s,f), map(g_i -> subs(x=s,g_i),gens)], samples);
    sample_ok := proc(n)
    local v, w;
        for v in values do
            if v[1]-add(AVERKOV_1_EXPR(w,n), w in v[2]) <= 0 then return false; end if;
        end do;
        return true;
    end proc;
    next_N := proc(n)
        # Retain the configured guess as an extra probe when doubling crosses it.
        if n<N_guess and N_guess<2*n then return N_guess; end if;
        return 2*n;
    end proc;
    exact_ok := n -> univariate_positive_on_cells(residual(n),cells,x);
    # Keep N_bot rejected and N_top sample-admissible; resume doubling when
    # N_top fails the exact check. No monotonicity assumption is needed for
    # correctness, and the returned exponent need not be the smallest one.
    do
        while not sample_ok(N_top) do
$ifdef ENABLE_BINARY_SEARCH_AVKL
            N_bot := N_top;
$endif
            N_top := next_N(N_top);
        end do;
$ifdef ENABLE_BINARY_SEARCH_AVKL
        # Bisect (N_bot,N_top] by samples alone. When samples are informative,
        # one exact check accepts the smallest sample-admissible exponent.
        N_lo, N_hi := N_bot, N_top;
        while N_hi-N_lo>1 do
            N_cur := iquo(N_hi+N_lo,2);
            if sample_ok(N_cur) then N_hi := N_cur; else N_lo := N_cur; end if;
        end do;
        if N_hi<N_top then
            if exact_ok(N_hi) then N_top := N_hi; break; end if;
            N_lo := N_hi;
        end if;
$endif
        if exact_ok(N_top) then
$ifdef ENABLE_BINARY_SEARCH_AVKL
            # Samples were not informative below N_top. Bisect between the
            # rejected N_lo and the verified N_top with exact checks; trusting
            # samples here would step the exponent up by one per exact check.
            while N_top-N_lo>1 do
                N_cur := iquo(N_top+N_lo,2);
                if sample_ok(N_cur) and exact_ok(N_cur) then N_top := N_cur; else N_lo := N_cur; end if;
            end do;
$endif
            break;
        end if;
$ifdef ENABLE_BINARY_SEARCH_AVKL
        N_bot := N_top;
$endif
        N_top := next_N(N_top);
    end do;
    DEBUG(__FILE__, __LINE__, lprint(">> Exact Averkov exponent",N_top));
    multipliers := map(g_i -> AVERKOV_SOS(g_i,N_top),gens);
    result := map(g_i -> 0, gens0);
    for i from 1 to nops(indices) do
        result[indices[i]] := multipliers[i];
    end do;
    return result;
$ifdef LOG_TIME
    finally
        END_LOG_TIME("averkov_lemma_7");
    end try;
$endif
end proc;
