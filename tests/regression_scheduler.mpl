# Check scheduler fairness, retry state, limits, and propagation of solver errors.
read "src/StrictlyPositiveCert.mpl":
kernelopts(opaquemodules=false):

check_scheduler := proc()
local x, f := 4/3-x^2, g := (1-x^2)^3, cert, original_trial;
local visits := [], caught, started, original_positive, spin_until;
    original_trial := eval(StrictlyPositiveCert:-monogenic_search_trial);
    try
        # Simulate a slow k=0 query while allowing the real k=1 search to finish.
        StrictlyPositiveCert:-monogenic_search_trial := proc(f, g, x, k, M, base, sg, lambda)
            visits := [op(visits), [k, lambda]];
            if k = 0 then error "time expired"; end if;
            return original_trial(f, g, x, k, M, base, sg, lambda);
        end proc;
        cert := StrictlyPositiveCert:-spCertificates(f, [g], x,
                                                     max_k=1, max_query_retries=1, max_search_time=10);
        if expand(f-cert[1]-cert[2]*g) <> 0
        or expand(cert[2]-3/2*(1-g)^2) <> 0 then
            error "deferred query blocked the later exponent";
        end if;
        if visits <> [[0,1/8], [0,1/8], [1,3/8], [1,3/4], [1,3/2]] then
            error "retry changed a bracket, restarted a search, or ignored its limit: %1", visits;
        end if;
        visits := [];
        caught := false;
        try
            StrictlyPositiveCert:-spCertificates(f,[g],x,
                                                 max_k=0,max_query_retries=0);
        catch: caught := evalb(StringTools:-Search("search exhausted",sprintf("%a",[lastexception])) > 0);
        end try;
        if not caught or visits <> [[0,1/8]] then
            error "public retry budget was ignored";
        end if;

        # A timed-out candidate can succeed on retry without consuming bisections.
        visits := [];
        StrictlyPositiveCert:-monogenic_search_trial := proc(f, g, x, k, M, base, sg, lambda)
            visits := [op(visits), [k, lambda]];
            if nops(visits) = 1 then error "time expired"; end if;
            return original_trial(f, g, x, k, M, base, sg, lambda);
        end proc;
        cert := StrictlyPositiveCert:-monogenicCertificates(x+3/2,1-x^2,x,
                                                            max_k=0,max_bisection=0,max_query_retries=1);
        if visits <> [[0,1/4],[0,1/4]]
        or expand(x+3/2-cert[1]-cert[2]*(1-x^2)) <> 0 then
            error "transient timeout lost its candidate or consumed its trial budget";
        end if;

        # Exponents are searched by doubling (k_min, k_min+1, k_min+3, ...),
        # then bisection between the last failure and the first success.
        # Each exponent here is decided by its first lambda.
        visits := [];
        StrictlyPositiveCert:-monogenic_search_trial := proc(f, g, x, k, M, base, sg, lambda)
            visits := [op(visits), k];
            return [1, 0, `if`(k >= 37, "ok", "infeasible")];
        end proc;
        StrictlyPositiveCert:-monogenicCertificates(f,g,x,max_k=100);
        if visits <> [0,1,3,7,15,31,63,47,39,35,37,36] then
            error "exponent doubling and bisection visited %1", visits;
        end if;
        # The doubling stage caps at max_k and still tries max_k itself.
        visits := [];
        StrictlyPositiveCert:-monogenicCertificates(f,g,x,max_k=40);
        if visits <> [0,1,3,7,15,31,40,35,37,36] then
            error "doubling did not stop at max_k: %1", visits;
        end if;
        visits := [];
        caught := false;
        try StrictlyPositiveCert:-monogenicCertificates(f,g,x,max_k=20);
        catch "monogenic certificate search exhausted max_k": caught := true;
        end try;
        if not caught or visits <> [0,1,3,7,15,20] then
            error "exponents below the threshold were reported as a certificate: %1", visits;
        end if;
        # k_min skips exponents whose product cannot dominate f's leading term:
        # deg 7 f against deg 2 g needs 2*(2k+1) >= 7, i.e. k >= 2.
        visits := [];
        try StrictlyPositiveCert:-monogenicCertificates(x^7+2,1-x^2,x,max_k=10);
        catch "monogenic certificate search exhausted max_k":
        end try;
        if visits <> [2,3,5,9,10] then error "k_min was not the first exponent: %1", visits; end if;

        # A budget spent while refining keeps the certificate already found.
        visits := [];
        StrictlyPositiveCert:-monogenic_search_trial := proc(f, g, x, k, M, base, sg, lambda)
        local spin_until := time()+3/10;
            visits := [op(visits), k];
            if k >= 5 then return [1, 0, "ok"]; end if;
            while time() < spin_until do end do;
            return [1, 0, "infeasible"];
        end proc;
        caught := false;
        try
            cert := StrictlyPositiveCert:-monogenicCertificates(f,g,x,max_k=100,max_search_time=1,
                                                                query_time_limit=10);
        catch: caught := true;
        end try;
        if caught or visits[1..5] <> [0,1,3,7,5] then
            error "refinement lost its certificate to the search budget: %1, %2", visits, lastexception;
        end if;

        # Query limits learned on one exponent carry over to the next one:
        # after k=0 needed one doubling, k=1 (taking 3/20 s) runs under the
        # doubled 1/5 s limit instead of timing out first at 1/10 s.
        visits := [];
        StrictlyPositiveCert:-monogenic_search_trial := proc(f, g, x, k, M, base, sg, lambda)
        local spin_until := time()+3/20;
            visits := [op(visits), k];
            if nops(visits) = 1 then error "time expired"; end if;
            if k = 0 then return [1, 0, "infeasible"]; end if;
            while time() < spin_until do end do;
            return [1, 0, "ok"];
        end proc;
        StrictlyPositiveCert:-monogenicCertificates(f,g,x,max_k=4,max_query_retries=1,
                                                    query_time_limit=1/10);
        if visits <> [0,0,1] then error "query limit was not carried across exponents: %1", visits; end if;

        # Errors other than timeouts must reach the caller unchanged.
        StrictlyPositiveCert:-monogenic_search_trial := proc()
            error "scheduler test solver failure";
        end proc;
        caught := false;
        try StrictlyPositiveCert:-monogenicCertificates(f,g,x);
        catch "scheduler test solver failure": caught := true;
        end try;
        if not caught then error "solver error was hidden as a timeout"; end if;

        # Exercise a real cooperative query timeout, not just the mock above.
        StrictlyPositiveCert:-monogenic_search_trial := proc()
        local j := 0;
            while true do j := j+1; end do;
        end proc;
        caught := false;
        try
            StrictlyPositiveCert:-monogenicCertificates(f,g,x,
                                                        max_k=0,query_time_limit=1/100,max_query_retries=0);
        catch: caught := evalb(StringTools:-Search("search exhausted",sprintf("%a",[lastexception])) > 0);
        end try;
        if not caught then error "query timeout did not retire its exhausted state"; end if;

        # A deadline must stop retries before all exponent/trial budgets run out.
        caught := false;
        try
            StrictlyPositiveCert:-spCertificates(f,[g],x,
                                                 max_search_time=1/10,query_time_limit=1/100,max_query_retries=20);
        catch: caught := evalb(StringTools:-Search("max_search_time",sprintf("%a",[lastexception])) > 0);
        end try;
        if not caught then error "public search deadline was ignored"; end if;

        # The single outer timelimit must surface from inside a monogenic
        # trial as the pipeline budget error, not as a deferred query.
        StrictlyPositiveCert:-monogenic_search_trial := proc()
        local j := 0;
            while true do j := j+1; end do;
        end proc;
        caught := false;
        started := time();
        try
            StrictlyPositiveCert:-spCertificates(f,[g],x,
                                                 max_search_time=1/2,query_time_limit=10,max_query_retries=20);
        catch "certificate search exhausted max_search_time during": caught := evalb(lastexception[3] = "monogenic search");
        end try;
        if not caught then error "outer budget was hidden by a monogenic trial: %1",lastexception; end if;
        if time()-started > 5 then error "outer budget overran inside a monogenic trial"; end if;
    finally
        StrictlyPositiveCert:-monogenic_search_trial := original_trial;
    end try;
    cert := timelimit(10,StrictlyPositiveCert:-spCertificates(f,[g],x));
    if expand(f-cert[1]-cert[2]*g) <> 0 or degree(cert[1],x) <> 18
    or SolveTools:-SemiAlgebraic([cert[1]<=0],[x]) <> [] then
        error "default scheduler did not resolve the Stengle regression";
    end if;
    # A caller's timelimit bypasses spCertificates' finally block. Once the
    # interrupted call's budget has passed, a later call reaching the
    # monogenic stage must not inherit that expired deadline.
    original_positive := eval(StrictlyPositiveCert:-univariate_positive_on_cells);
    StrictlyPositiveCert:-univariate_positive_on_cells := proc() while true do end do; end proc;
    try
        timelimit(1/5,StrictlyPositiveCert:-spCertificates(x+3/2,[1-x^2],x,
                                                          use_univariate_heuristics=false,max_search_time=1/2));
    catch "time expired":
    finally
        StrictlyPositiveCert:-univariate_positive_on_cells := eval(original_positive);
    end try;
    spin_until := time()+1/2;
    while time() < spin_until do end do;
    cert := StrictlyPositiveCert:-spCertificates(x+3/2,[1-x^2],x,use_univariate_heuristics=false);
    if expand(x+3/2-cert[1]-cert[2]*(1-x^2)) <> 0 then
        error "interrupted search left a stale deadline";
    end if;
    printf("PASS: exponent doubling and bisection, retry state, query limits, deadline, solver errors, and Stengle regression\n");
end proc:
check_scheduler():
