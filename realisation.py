import main
C = 0.37
a = -2
b = 2

main.one_1()
main.one_2_1()
main.one_2_2()
main.one_2_3()
main.one_3()


print(main.grid_search(lambda x: x + 2, 10, 14))
print(main.dichotomy(lambda x: x + 9, 10, 14))
print(main.golden_section(lambda x: (x - C) ** 2, a, b))
print(main.fibonacci(lambda x:(x - C) ** 4, a, b))


main.three_1()
main.three_2()
main.three_3()
main.three_4()
main.three_5()


main.four_1_1()
main.four_1_2()
main.four_2()
main.four_3()
main.four_4()
main.four_5()


main.five_1()
main.five_2()
main.five_3()


main.six_1()
main.six_2_1()
main.six_2_2()
main.six_3()


main.brent_search(main.f_3, a, b)
main.seven_3()