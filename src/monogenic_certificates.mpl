# Exact monogenic certificates, ported from monogenicCert.wl.
# Return [sigma0, sigma1] with f = sigma0 + sigma1*g.  The default output
# contains SOS polynomials, matching spCertificates.  With output_sos=true,
# each sigma is a list of [weight, polynomial] pairs representing weighted squares.
# The optional decomposition uses Schweighofer's quadratic reduction (univsos1).
local monogenic_positive_on_R := proc(poly, x)
local p := expand(poly);
    if p = 0 then return false; end if;
    return type(degree(p, x), even) and lcoeff(p, x) > 0
    and not univariate_has_real_root(p, x);
end proc;

local monogenic_status_lambda := proc(f, g, sg, lambda, x, regions := FAIL)
local h := expand(f-lambda*sg), too_big, too_small, cells := regions;
    if monogenic_positive_on_R(h, x) then return "ok"; end if;
    if cells=FAIL then cells := monogenic_sign_regions(g,x); end if;
    too_big := not univariate_positive_on_cells(h,cells[1],x);
    too_small := not univariate_positive_on_cells(h,cells[3],x);
    if too_big and too_small then return "infeasible";
    elif too_big then return "big";
    else return "small";
    end if;
end proc;

# One resumable search trial. Polynomial construction is included in its time limit.
local monogenic_search_trial := proc(f, g, x, k, M, base0, sg0, lambda, regions := FAIL)
local base := base0, sg := sg0;
    if base = FAIL then
        base := expand(((M-g)/M)^k);
        sg := expand(base^2*g);
    end if;
    return [base, sg, monogenic_status_lambda(f, g, sg, lambda, x, regions)];
end proc;

# The sign chart of g is shared by normalization and every lambda trial.
local monogenic_sign_regions := proc(g, x)
local chart := univariate_sign_chart(g,x);
    return [univariate_select_cells(chart,"positive"),
            univariate_select_cells(chart,"nonnegative"),
            univariate_select_cells(chart,"nonpositive")];
end proc;

# Numerical starting point 2^ceil(log2(max g)) for the exact dyadic search of
# M in monogenic_search_bounds. It only saves steps: the doubling and halving
# loops there are monotone and decide every step exactly, so they reach the
# same M from any start. Starting at M=1 cost one realroot per power of two.
local monogenic_guess_M := proc(g, x)
local crit, gmax;
    try
        crit := [fsolve(diff(g,x),x)];
        if crit = [] then return 1; end if;
        gmax := max(map(c -> evalf(subs(x=c,g)), crit));
        if not type(gmax, numeric) then return 1; end if;
        if gmax <= 2^(-20) then return 2^(-20); end if;
        return 2^ceil(evalf(log[2](gmax)));
    catch:
        return 1;
    end try;
end proc;

# Normalize once, under the overall search time limit. Keep the original
# dyadic choices of m and M, including equality and the lower cap for M.
local monogenic_search_bounds := proc(f, g, x)
local m := 1, M := 1, regions := monogenic_sign_regions(g,x);
    if regions[2] <> [] then
        if not univariate_positive_on_cells(f,regions[2],x) then
            error "f must be strictly positive on the nonnegative set of g";
        end if;
        while univariate_positive_on_cells(f-2*m,regions[2],x,false) do m:=2*m; end do;
        while not univariate_positive_on_cells(f-m,regions[2],x,false) do m:=m/2; end do;
        # Since M>0, {g>=0,g>M} equals {g>M} on the whole real line.
        M := monogenic_guess_M(g,x);
        while not univariate_nonnegative_on_R(M-g,x) do M:=2*M; end do;
        while M>1/2^20 and univariate_nonnegative_on_R(M/2-g,x) do M:=M/2; end do;
    end if;
    return [m,M,regions];
end proc;

# A nondegenerate realroot interval isolates a root in its open interior;
# an endpoint may be a different root. Preserve that interior root when bisecting.
local monogenic_refine_interval := proc(q, x, interval, width)
local a := interval[1], b := interval[2], midpoint, qa, qb, qm, sequence := FAIL;
    while b-a > width do
        midpoint := (a+b)/2;
        qm := subs(x=midpoint, q);
        if qm = 0 then return [midpoint, midpoint]; end if;
        qa := subs(x=a, q);
        qb := subs(x=b, q);
        if qa = 0 or qb = 0 then
            if sequence = FAIL then sequence := sturmseq(q,x); end if;
            # sturm counts (a,midpoint], excluding any other root at a.
            if sturm(sequence,x,a,midpoint)>0 then
                b := midpoint;
            else
                a := midpoint;
            end if;
        elif qa*qm < 0 then b := midpoint;
        else a := midpoint;
        end if;
    end do;
    return [a, b];
end proc;

local monogenic_sos_step := proc(f, x, max_sos_iterations)
local n := degree(f, x), a, b, e, fp, q, intervals, width, candidates;
local iteration, interval, t, ft, fpt, p, r;
    if n = 0 then return [[[f, 1]], []]; end if;
    if n = 2 then
        a := coeff(f, x, 2); b := coeff(f, x, 1); e := coeff(f, x, 0);
        return [[[a, x+b/(2*a)], [e-b^2/(4*a), 1]], []];
    end if;
    fp := diff(f, x);
    q := quo(fp, gcd(fp, diff(fp, x)), x);
    intervals := realroot(q);
    for iteration from 1 to max_sos_iterations do
        width := 1/2^iteration;
        intervals := map(interval -> monogenic_refine_interval(q, x, interval, width), intervals);
        candidates := {};
        for interval in intervals do
            candidates := candidates union
            {interval[1]-width, interval[1], interval[2], interval[2]+width};
        end do;
        for t in sort(convert(candidates, list)) do
            ft := subs(x=t, f); fpt := subs(x=t, fp);
            p := quo(expand(f-ft-fpt*(x-t)), (x-t)^2, x);
            r := expand(p-fpt^2/(4*ft));
            if monogenic_positive_on_R(r, x) then
                return [[[ft, 1+fpt/(2*ft)*(x-t)]], [t, r]];
            end if;
        end do;
    end do;
    return FAIL;
end proc;

local monogenic_exact_sos := proc(poly, x, max_sos_iterations)
local f := expand(poly), squares := [], pref := 1, step, term;
    if f = 0 then return []; end if;
    if not monogenic_positive_on_R(f, x) then
        error "SOS decomposition requires a strictly positive polynomial";
    end if;
    while true do
        step := monogenic_sos_step(f, x, max_sos_iterations);
        if step = FAIL then
            error "exact SOS decomposition exhausted max_sos_iterations=%1", max_sos_iterations;
        end if;
        for term in step[1] do
            squares := [op(squares), [term[1], expand(pref*term[2])]];
        end do;
        if step[2] = [] then return squares; end if;
        pref := pref*(x-step[2][1]);
        f := step[2][2];
    end do;
end proc;

monogenicCertificates := proc(f0, g0, x::name,
                              {max_k::nonnegint := 100, max_bisection::nonnegint := 200,
                               query_time_limit::positive := 1/10, max_query_retries::nonnegint := 4,
                               max_search_time::positive := 300,
                               max_sos_iterations::nonnegint := 64, output_sos::truefalse := false})
local f := expand(f0), g := expand(g0), dg, df, m, M, regions;
local k, k_min, lo, hi, step, result, best := FAIL, level := 0;
local started := time[real](), try_exponent;
    if not type(f, polynom(rational, x)) or not type(g, polynom(rational, x)) then
        error "f and g must be univariate polynomials with rational coefficients";
    end if;
    if g = 0 then error "g must have a compact nonnegative set"; end if;
    dg := degree(g, x); df := degree(f, x);
    if not type(dg, even) or lcoeff(g, x) >= 0 then
        error "g must have even degree and negative leading coefficient";
    end if;
    # A negative constant makes the feasible set empty. The search family
    # has only constant multipliers here, so use an explicit square identity.
    if dg = 0 then
        if output_sos then
            return [[[1, (f+1)/2]], [[-1/g, (f-1)/2]]];
        end if;
        return [expand(((f+1)/2)^2), expand(-((f-1)/2)^2/g)];
    end if;
    m, M, regions := op(timelimit(max_search_time, monogenic_search_bounds(f, g, x)));

    # Bisect lambda for one exponent k, starting from lambda = m*(2k+1)/(2M).
    # Returns [h, base, lambda, k] on success; "infeasible" when one lambda is
    # both too big on {g>0} and too small on {g<=0}, which rules out every
    # lambda for this k (h is monotone in lambda on each region); "undecided"
    # when the bisection or retry budget is spent, which proves nothing.
    # Query limits grow geometrically: level counts the doublings needed so
    # far and is shared by all exponents, so once trials take longer than
    # query_time_limit, later (larger, slower) trials do not pay the short
    # timed-out attempts again. max_query_retries bounds consecutive timeouts
    # of one candidate.
    try_exponent := proc(k)
    local lambda := m*(2*k+1)/(2*M), lo := 0, hi := 0, iteration := 0, retries := 0;
    local base := FAIL, sg := FAIL, trial, status, remaining, allowance;
        while true do
            remaining := max_search_time-(time[real]()-started);
            if remaining <= 0 then
                error "monogenic certificate search exhausted max_search_time=%1", max_search_time;
            end if;
            allowance := min(query_time_limit*2^level, remaining);
            try
                trial := timelimit(allowance,
                                   monogenic_search_trial(f, g, x, k, M, base, sg, lambda, regions));
            catch "time expired":
                DEBUG(__FILE__, __LINE__, lprint(">> Deferred monogenic trial k, iteration, retry", k, iteration, retries));
                if retries >= max_query_retries then return "undecided"; end if;
                # Keep the same lambda and brackets; timeouts prove nothing.
                retries := retries+1;
                level := level+1;
                next;
            end try;
            base, sg, status := op(trial);
            retries := 0;
            if status = "ok" then
                return [expand(f-lambda*sg), base, lambda, k];
            elif status = "infeasible" then
                return "infeasible";
            elif iteration >= max_bisection then
                return "undecided";
            end if;
            if status = "small" then lo := lambda; else hi := lambda; end if;
            if lo = 0 then lambda := hi/2;
            elif hi = 0 then lambda := 2*lo;
            else lambda := (lo+hi)/2;
            end if;
            iteration := iteration+1;
        end do;
    end proc;

    # Below k_min the product lambda*base^2*g cannot dominate the leading
    # term of f, unless f is already of even degree with positive leading
    # coefficient.
    if type(df, even) and lcoeff(f, x) > 0 then
        k_min := 0;
    else
        k_min := max(0, ceil((df/dg-1)/2));
    end if;

    # Search on the exponent k. Larger k makes the damping factor
    # ((M-g)/M)^(2k) stronger, so feasibility is treated as monotone in k:
    # 1. Doubling: try k_min, k_min+1, k_min+3, k_min+7, ..., capped at max_k,
    #    until one exponent yields a certificate.
    # 2. Bisection: between the last exponent that failed and the first that
    #    succeeded, look for a smaller exponent (a lower-degree certificate).
    # Every returned certificate is verified exactly by its own trial, so if
    # monotonicity fails the search only loses minimality, never soundness.
    # The cost of a trial grows quickly with k, so this visits O(log k) exponents
    # where a scan of every k up to the answer would visit k of them.
    lo := k_min-1;
    k := k_min;
    step := 1;
    while k <= max_k do
        result := try_exponent(k);
        if type(result, list) then
            best := result;
            break;
        end if;
        lo := k;
        if k = max_k then break; end if;
        k := min(k+step, max_k);
        step := 2*step;
    end do;
    if best = FAIL then
        error "monogenic certificate search exhausted max_k=%1, max_bisection=%2, and max_query_retries=%3", max_k, max_bisection, max_query_retries;
    end if;
    hi := best[4];
    # Refinement only lowers the degree: once the budget is spent, keep the
    # certificate already found instead of failing.
    try
        while hi-lo > 1 do
            k := iquo(lo+hi, 2);
            result := try_exponent(k);
            if type(result, list) then
                best := result;
                hi := k;
            else
                lo := k;
            end if;
        end do;
    catch "monogenic certificate search exhausted max_search_time", "time expired":
        DEBUG(__FILE__, __LINE__, lprint(">> Monogenic exponent refinement stopped by the search budget at k", hi));
    end try;

    DEBUG(__FILE__, __LINE__, lprint(">> monogenic certificate k, lambda", best[4], best[3]));
    if output_sos then
        return [monogenic_exact_sos(best[1], x, max_sos_iterations), [[best[3], best[2]]]];
    end if;
    return [best[1], expand(best[3]*best[2]^2)];
end proc;
