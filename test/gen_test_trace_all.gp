decode(n,t) = {
    s = 0; e = 0;
    while(n, s = s + bittest(n,0)*t^e; e = e + 1; n = n >> 1);
    s;
}

print_line(s,C,N,t) = {
    printf("    ");
    for(i = s, min(s+C-1,N-1), a_6 = decode(i,t); printf("%d, ", N+1 - ellinit([1,0,0,0,a_6],t).no));
    printf("\n");
}

generate_traces(d,t) = {
    N = 2^d;
    LINE_TRACE_COUNT = 20;

    printf("const int trace_check_%d[] = {\n", d);
    i = 1;
    while(i < N, print_line(i,LINE_TRACE_COUNT,N,t); i = i + LINE_TRACE_COUNT);
    print("};\n")
}

\\ NOTE: we use conway polynomials: same as flint does
print("#pragma once\n");
generate_traces(3, ffgen(Mod(1,2)*t^3 + Mod(1,2)*t + 1, 't));
generate_traces(4, ffgen(Mod(1,2)*t^4 + Mod(1,2)*t + 1, 't));
generate_traces(5, ffgen(Mod(1,2)*t^5 + Mod(1,2)*t^2 + 1, 't));
generate_traces(6, ffgen(Mod(1,2)*t^6 + Mod(1,2)*t^4 + Mod(1,2)*t^3 + Mod(1,2)*t + 1, 't));
generate_traces(7, ffgen(Mod(1,2)*t^7 + Mod(1,2)*t + 1, 't));
generate_traces(8, ffgen(Mod(1,2)*t^8 + Mod(1,2)*t^4 + Mod(1,2)*t^3 + Mod(1,2)*t^2 + 1, 't));
generate_traces(9, ffgen(Mod(1,2)*t^9 + Mod(1,2)*t^4 + 1, 't));
generate_traces(10, ffgen(Mod(1,2)*t^10 + Mod(1,2)*t^6 + Mod(1,2)*t^5 + Mod(1,2)*t^3 + Mod(1,2)*t^2 + Mod(1,2)*t + 1, 't));
generate_traces(11, ffgen(Mod(1,2)*t^11 + Mod(1,2)*t^2 + 1, 't));
generate_traces(12, ffgen(Mod(1,2)*t^12 + Mod(1,2)*t^7 + Mod(1,2)*t^6 + Mod(1,2)*t^5 + Mod(1,2)*t^3 + Mod(1,2)*t + 1, 't));
generate_traces(13, ffgen(Mod(1,2)*t^13 + Mod(1,2)*t^4 + Mod(1,2)*t^3 + Mod(1,2)*t + 1, 't));
generate_traces(14, ffgen(Mod(1,2)*t^14 + Mod(1,2)*t^7 + Mod(1,2)*t^5 + Mod(1,2)*t^3 + 1, 't));
generate_traces(15, ffgen(Mod(1,2)*t^15 + Mod(1,2)*t^5 + Mod(1,2)*t^4 + Mod(1,2)*t^2 + 1, 't));
print("");
quit;
