decode(n,t) = {
    s = 0; e = 0;
    while(n, s = s + bittest(n,0)*t^e; e = e + 1; n = n >> 1);
    s;
}

a_1 = 0;
a_2 = 0;

print_a3_a4(a_3,a_4, N,t) = {
    printf("    ");
    for(i = 0, N-1, a_6 = decode(i,t); printf("%d, ", ellinit([a_1,a_2,a_3,a_4,a_6],t).no));
    print("")
}
print_a3(a_3, N,t) = {
    for(i = 0, N-1, a_4 = decode(i,t); print_a3_a4(a_3,a_4, N,t));
}
generate_tests(d,t) = {
    N = 2^d;

    printf("const unsigned point_count_check_%d[] = {\n", d);
    \\ print_a3(1, N,t);
    for(i = 1, N-1, a_3 = decode(i,t); print_a3(a_3, N,t));
    print("};\n")
}

print("#pragma once\n");
generate_tests(2, ffgen(Mod(1,2)*t^2 + Mod(1,2)*t + 1, 't));
generate_tests(3, ffgen(Mod(1,2)*t^3 + Mod(1,2)*t + 1, 't));
generate_tests(4, ffgen(Mod(1,2)*t^4 + Mod(1,2)*t + 1, 't));
generate_tests(5, ffgen(Mod(1,2)*t^5 + Mod(1,2)*t^2 + 1, 't));
generate_tests(6, ffgen(Mod(1,2)*t^6 + Mod(1,2)*t^4 + Mod(1,2)*t^3 + Mod(1,2)*t + 1, 't));
generate_tests(7, ffgen(Mod(1,2)*t^7 + Mod(1,2)*t + 1, 't));
print("");
quit;
