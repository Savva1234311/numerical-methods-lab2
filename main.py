import matplotlib.pyplot as plt
import numpy as np
import mpmath as mp
import math


C = 0.37
R = 0.4
a = -2
b = 2
h = 0.5
k = 2

def reduction(f, a, b, c, d):
    if not(a < c < d < b):
        return False

    fc, fd = f(c), f(d)
    if fc < fd:
        return a, d
    if fc > fd:
        return c, b
    return c, d

def monoton_up_func(x):
    return 5 * x


def monoton_down_func(x):
    return -5 * x


def one_1():
    print("случай a:", reduction(monoton_up_func, 2, 10, 4, 6))
    print("случай б:", reduction(monoton_down_func, 2, 10, 4, 6))
    print("случай в:", reduction(lambda x: (x - 5) ** 2, 2, 10, 4, 6))
    return


def one_2_1():
    points = [x for x in range(1, 12)]
    values = [monoton_up_func(x) for x in range(1, 12)]
    for i in range(1, 11):
         if not(points[i] > points[0] and values[i] > values[0]):
             print("!минимум не в первой точке отрезка")
             return False
    print("минимум монотонно возрастающей f в самом начале отрезка!")
    return True


def one_2_2():
    points = [x for x in range(1, 12)]
    values = [monoton_down_func(x) for x in range(1, 12)]
    for i in range(0, 10):
         if not(points[i] < points[-1] and values[i] > values[-1]):
             print("!минимум не в последней точке отрезка")
             return False
    print("минимум монотонно убывающей f в самом конце отрезка!")
    return True


def one_2_3():
    a_k, b_k = reduction(monoton_up_func, 2, 10, 4, 7)
    L_k = b_k - a_k
    x_center = (a_k + b_k) / 2
    x_star = a_k if monoton_up_func(a_k) < monoton_up_func(b_k) else b_k
    E_x = abs(x_center - x_star)
    if E_x > L_k / 2:
        print("!Ошибка по x больше половины длины интервала")
        return False
    print(f"Ex={E_x}, L_k/2={L_k / 2} -> середина промахивается не больше L_k/2!")
    return True


f1 = lambda x:(x - C) ** 2
f2 = lambda x:(x - C) ** 4
def one_3():
    x_approx = C + 0.01
    for name, f in [("(x-c)**2", f1), ("(x-c)**4", f2)]:
        Ex = abs(x_approx - C)
        Ef = f(x_approx) - f(C)
        print(f"{name}: Ex={Ex:.1e}, Ef={Ef:.1e}")
    return


def grid_search(f, a, b, e_x=1e-4, N=4, budget=float("inf")):
    if N + 1 > budget:
        return {"x": None, "f": None, "interval": None,
                "N_f": N + 1, "reason": "превышен лимит"}
    nf = [0]

    def F(x):
        nf[0] += 1
        return f(x)

    a_k, b_k = a, b
    L_k = b - a
    values = [[0, F(a)]]
    reason = "точность"

    while L_k > 2 * e_x:
        if nf[0] + N > budget:
            reason = "бюджет"
            break
        for i in range(1, N + 1):
            values.append([i, F(a_k + L_k / N * i)])
        i_star, f_star = min(values, key=lambda v: v[1])
        a_k, b_k = (a_k + L_k / N * max(0, i_star - 1),
                    a_k + L_k / N * min(N, i_star + 1))
        L_k = b_k - a_k
        values = [[0, f_star]]

    x_hat = (a_k + b_k) / 2
    return {"x": x_hat, "f": F(x_hat), "interval": (a_k, b_k),
            "N_f": nf[0], "reason": reason}


def dichotomy(f, a, b, e_x=1e-4, delta=1e-8, budget=float("inf")):
    nf = [0]

    def F(x):
        nf[0] += 1
        return f(x)

    F(a), F(b)
    history = []
    reason = "точность"

    while b - a > 2 * e_x:
        if nf[0] + 2 > budget:
            reason = "бюджет"
            break
        m = (a + b) / 2
        c, d = m - delta / 2, m + delta / 2
        history.append((a, b, c, d))
        if F(c) <= F(d):
            b = d
        else:
            a = c

    x_hat = (a + b) / 2
    return {"x": x_hat, "f": F(x_hat), "interval": (a, b),
            "N_f": nf[0], "reason": reason, "history": history}


def golden_section(f, a, b, e_x=1e-4, budget=float("inf")):
    TAU = (5 ** 0.5 - 1) / 2
    nf = [0]

    def F(x):
        nf[0] += 1
        return f(x)

    F(a), F(b)
    history = []
    reason = "точность"

    c = b - TAU * (b - a)
    d = a + TAU * (b - a)
    fc, fd = F(c), F(d)

    while b - a > 2 * e_x:
        if nf[0] + 1 > budget:
            reason = "бюджет"
            break
        history.append((a, b, c, d))
        if fc <= fd:
            b = d
            d, fd = c, fc
            c = b - TAU * (b - a)
            fc = F(c)
        else:
            a = c
            c, fc = d, fd
            d = a + TAU * (b - a)
            fd = F(d)

    x_hat = (a + b) / 2
    return {"x": x_hat, "f": F(x_hat), "interval": (a, b),
            "N_f": nf[0], "reason": reason, "history": history}


def fibonacci(f, a, b, e_x=1e-4, budget=float("inf")):
    nf = [0]

    def F(x):
        nf[0] += 1
        return f(x)

    fib = [1, 1]
    if budget == float("inf"):
        while fib[-1] < (b - a) / (2 * e_x):
            fib.append(fib[-1] + fib[-2])
    else:
        while len(fib) - 1 < max(2, int(budget) - 4):
            fib.append(fib[-1] + fib[-2])
    n = len(fib) - 1

    F(a), F(b)
    history = []
    reason = "точность" if budget == float("inf") else "бюджет"

    c = a + fib[n - 2] / fib[n] * (b - a)
    d = a + fib[n - 1] / fib[n] * (b - a)
    fc, fd = F(c), F(d)

    for k in range(n, 1, -1):
        if b - a <= 2 * e_x:
            break
        if nf[0] + 1 > budget:
            reason = "бюджет"
            break
        history.append((a, b, c, d))
        if fc <= fd:
            b = d
            if k == 2:
                break
            d, fd = c, fc
            c = a + fib[k - 3] / fib[k - 1] * (b - a)
            fc = F(c)
        else:
            a = c
            if k == 2:
                break
            c, fc = d, fd
            d = a + fib[k - 2] / fib[k - 1] * (b - a)
            fd = F(d)

    x_hat = (a + b) / 2
    return {"x": x_hat, "f": F(x_hat), "interval": (a, b),
            "N_f": nf[0], "reason": reason, "history": history}


def three_1():
    f = lambda x: (x - 0.37) ** 2
    a, b = -2, 2

    def get_metrics(res):
        intervals = [(step[0], step[1]) for step in res["history"]] + [res["interval"]]
        L = [right - left for left, right in intervals]
        r = [L[k + 1] / L[k] for k in range(len(L) - 1)]
        return L, r

    methods = {
        "Дихотомия": dichotomy(f, a, b),
        "Золотое сечение": golden_section(f, a, b),
        "Фибоначчи": fibonacci(f, a, b),
    }

    fig, axes = plt.subplots(1, 2, figsize=(13, 5))

    for name, res in methods.items():
        L, r = get_metrics(res)
        axes[0].plot(range(len(L)), L, marker='o', label=name)
        axes[1].plot(range(len(r)), r, marker='o', label=name)

    axes[0].set_title("Длина интервала неопределённости $L_k$")
    axes[0].set_xlabel("Номер итерации k")
    axes[0].set_ylabel("$L_k$")
    axes[0].set_yscale("log")
    axes[0].grid(True)
    axes[0].legend()

    axes[1].set_title("Отношение соседних длин $r_k = L_{k+1} / L_k$")
    axes[1].set_xlabel("Номер итерации k")
    axes[1].set_ylabel("$r_k$")
    axes[1].grid(True)
    axes[1].legend()

    plt.tight_layout()
    plt.show()


def three_2():
    f = lambda x: (x - 0.37) ** 2
    a, b = -2, 2
    delta = 1e-4

    res = dichotomy(f, a, b, e_x=1e-8, delta=delta, budget=55)

    intervals = [(s[0], s[1]) for s in res["history"]] + [res["interval"]]
    L_fact = [right - left for left, right in intervals]
    r_fact = [L_fact[k + 1] / L_fact[k] for k in range(len(L_fact) - 1)]

    L_0 = b - a
    L_teor = [(L_0 - delta) / (2 ** k) + delta for k in range(len(L_fact))]

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))

    axes[0].plot(L_fact, 'o-', label="Факт из dichotomy()")
    axes[0].plot(L_teor, '--', label=r"Теория: $(L_0 - \delta)/2**k + \delta$")
    axes[0].axhline(delta, color='red', linestyle=':', label=r"Предел $L_k \to \delta$")
    axes[0].set_title(r"Сходимость длины интервала $L_k$ к $\delta$")
    axes[0].set_xlabel("Итерация k")
    axes[0].set_ylabel(r"$L_k$")
    axes[0].set_yscale("log")
    axes[0].grid(True)
    axes[0].legend()

    axes[1].plot(r_fact, 'o-', color='purple', label=r"Фактическое $r_k = L_{k+1}/L_k$")
    axes[1].axhline(0.5, color='gray', linestyle='--', label="Начальное значение 0.5")
    axes[1].axhline(1.0, color='red', linestyle=':', label="Предел при $k \\to \\infty$ (1.0)")
    axes[1].set_title(r"Рост отношения $r_k$ от 0.5 к 1")
    axes[1].set_xlabel("Итерация k")
    axes[1].set_ylabel(r"$r_k$")
    axes[1].grid(True)
    axes[1].legend()

    plt.tight_layout()
    plt.show()


def three_3():
    f = lambda x: (x - 0.37) ** 2
    res = golden_section(f, -2, 2, e_x=1e-4)

    intervals = [(step[0], step[1]) for step in res["history"]] + [res["interval"]]
    L = [b - a for a, b in intervals]

    r = [L[k + 1] / L[k] for k in range(len(L) - 1)]

    TAU = (5 ** 0.5 - 1) / 2
    print(f"Теоретическое TAU: {TAU:.6f}")
    print("Фактические отношения по шагам:", [round(val, 6) for val in r])


def three_4():
    f = lambda x: (x - 0.37) ** 2
    res = fibonacci(f, -2, 2, e_x=1e-4)

    intervals = [(step, step) for step in res["history"]] + [res["interval"]]
    L = [b - a for a, b, c, d in res["history"]] + [res["interval"][1] - res["interval"][0]]
    r = [L[k + 1] / L[k] for k in range(len(L) - 1)]

    TAU = (5 ** 0.5 - 1) / 2
    print(f"Золотое сечение TAU: {TAU:.6f}")
    print("Коэффициенты Фибоначчи по шагам:", [round(val, 6) for val in r])


def three_5():
    text = """
     1. Золотое сечение:
    График полностью совпадает с теорией - коэффициент r_k строго постоянен
    и равен TAU (+-)= 0.618 на всех итерациях, так как алгоритм не зависит от шага k и параметра delta.

     2. Дихотомия:
    Теоретический предел r_k -> 1 при k -> sup не достигается на стандартном графике,
    так как алгоритм останавливается по критерию точности (L_k <= 2*e_x) задолго до того,
    как длина интервала L_k станет сопоставима с малым параметром delta (1e-8).
    Поэтому на всём графике виден только начальный режим: r_k (+-)= 0.5.
    
     3. Золотое сечение:
    Различий между аналитикой и графиком нет - линия на графике r_k идеально
    горизонтальна и на всех шагах равна константе TAU = (√5 - 1)/2 (+-)= 0.618.
    Причина: коэффициент сжатия задаётся фиксированным иррациональным числом TAU
    и не зависит ни от номера итерации k, ни от параметра delta, ни от точности e_x.

     4. Метод Фибоначчи:
    В начале график совпадает с теоретическим пределом (r_k (+-)= 0.618), но на последних
    шагах отклоняется от него (колеблется около 0.6 и падает до 0.5). Это связано с тем,
    что алгоритм использует дискретные отношения малых чисел Фибоначчи F_{m-1}/F_m,
    а не их предел при m -> sup, и завершается досрочно по условию точности.
    """
    print(text)


f_1 = lambda x: x + 0
f_2 = lambda x: -x
f_3 = lambda x: (x - C) ** 2
f_4 = lambda x: abs(x - C)
f_5 = lambda x: (x - C) ** 4
f_6 = lambda x: np.maximum(0, np.abs(x - C) - R) ** 2


def graph(a, b, f, name_title, label, points, color):
    x = np.linspace(a, b, points)
    y = f(x)
    plt.figure(1, (9, 6),facecolor="white", edgecolor="purple")
    plt.plot(x, y, color=color, linestyle="-", linewidth=1.8, marker="o", label=label)
    plt.title(name_title)
    plt.grid()
    plt.xlabel("X")
    plt.ylabel("Y")
    plt.legend()
    #plt.savefig()
    plt.show()


def four_1_1():
    analysis = f"""
    1. f_1(x) = x:
       - f_* = -2, X_* = {{-2}}
       - Монотонность: строго возрастает на всём [-2, 2] (минимум на левой границе).

    2. f_2(x) = -x:
       - f_* = -2, X_* = {{2}}
       - Монотонность: строго убывает на всём [-2, 2] (минимум на правой границе).

    3. f_3(x) = (x - {C})**2:
       - f_* = 0, X_* = {{{C}}} (так как чётная степень >= 0 и равна 0 только при x = c).
       - Монотонность: строго убывает на [-2, {C}] и строго возрастает на [{C}, 2].

    4. f_4(x) = |x - {C}|:
       - f_* = 0, X_* = {{{C}}} (по свойству модуля |u| >= 0, равенство при u = 0).
       - Монотонность: строго убывает на [-2, {C}] и строго возрастает на [{C}, 2] (кусочно-линейная).

    5. f_5(x) = (x - {C})**4:
       - f_* = 0, X_* = {{{C}}} (чётная степень >= 0, очень пологий минимум вблизи x = C).
       - Монотонность: строго убывает на [-2, {C}] и строго возрастает на [{C}, 2].

    6. f_6(x) = (max{{|x - {C}| - {R}, 0}})**2:
       - f_* = 0, X_* = [{C - R:.2f}, {C + R:.2f}] = [-0.03, 0.77] (так как |x - C| <= R внутри этого отрезка).
       - Монотонность: строго убывает на [-2, -0.03], постоянна (равна 0) на [-0.03, 0.77], строго возрастает на [0.77, 2].
    """
    print(analysis)
    funcs = [
        (f_1, "f_1", "f(x) = x", 30, "green"),
        (f_2, "f_2", "f(x) = -x", 30, "blue"),
        (f_3, "f_3", "f(x) = (x - 0.37)**2", 30, "pink"),
        (f_4, "f_4", "f(x) = |x - 0.37|", 100, "indigo"),
        (f_5, "f_5", "f(x) = (x - 0.37)**4", 30, "red"),
        (f_6, "f_6", "f(x) = (max{|x - 0.37| - 0.4, 0})**2", 100, "orange")]
    for func, title, label, points, color in funcs:
        graph(a, b, func, title, label, points, color)


dist = lambda x: max(0.0, abs(x - C) - R)
def four_1_2():
    e_x = 1e-4

    methods = [
        ("Сетка", grid_search),
        ("Дихотомия", dichotomy),
        ("Золотое сечение", golden_section),
        ("Фибоначчи", fibonacci)]

    print("1. Расстояние dist(x, X_*) = max(|x - C| - R, 0) для f_6")
    print("Контрольные точки (слева, внутри, справа от [-0.03, 0.77]):")
    for x_val in [-1.0, 0.2, 1.5]:
        print(f"  x = {x_val:5.2f} -> dist = {dist(x_val):.4f}")

    print("\nРезультаты методов на f_6:")
    for name, method in methods:
        res = method(f_6, a, b, e_x=e_x)
        print(f"  {name:17s} | x = {res['x']:9.6f} | dist = {dist(res['x']):.6f} | N_f = {res['N_f']}")

    tests = [
        ("2. Постоянная функция f_0(x) = 1", lambda x: 1.0),
        ("3. Граничный минимум (x - 2)**2", lambda x: (x - 2) ** 2)]

    for title, func in tests:
        print(f"\n {title} (e_x = 1e-4)")
        for name, method in methods:
            res = method(func, a, b, e_x=e_x)
            print(f"  {name:17s} | x = {res['x']:9.6f} | f(x) = {res['f']:.2e} | N_f = {res['N_f']}")


E_x = [10**-2, 10**-4, 10**-6]
funcs = [f_1, f_2, f_3, f_4, f_5, f_6]
metods = [grid_search, dichotomy, golden_section, fibonacci]

def four_2():
    names = ["f1: x", "f2: -x", "f3: (x-C)**2", "f4: |x-C|", "f5: (x-C)**4", "f6: max(|x - C| - R, 0)**2"]
    x_trues = [a, b, C, C, C, C]

    header = f"{'Функция':<29} | {'eps':<6} | {'Метод':<15} | {'N_f':<8} | {'x*':<11} | {'|x*-x_true|':<11} | {'Статус'}"
    print(header)
    print("-" * len(header))

    for idx, func in enumerate(funcs):
        name = names[idx]
        x_true = x_trues[idx]

        for e_x in E_x:
            N_grid = math.ceil((b - a) / e_x)
            results = [
                ("Сетка", grid_search(func, a, b, e_x, N=N_grid, budget=10**5)),
                ("Дихотомия", dichotomy(func, a, b, e_x)),
                ("Золотое сеч.", golden_section(func, a, b, e_x)),
                ("Фибоначчи", fibonacci(func, a, b, e_x))]

            for m_name, res in results:
                if res["x"] is None:
                    x_str, err_str = "-", "-"
                else:
                    x_str = f"{res['x']:.6f}"
                    err = dist(res["x"]) if idx == 5 else abs(res["x"] - x_true)
                    err_str = f"{err:.2e}"

                print(
                    f"{name:<29} | {e_x:<6.0e} | {m_name:<15} | {res['N_f']:<8} | "
                    f"{x_str:<11} | {err_str:<11} | {res['reason']}")
        print("-" * len(header))


def four_3():
    budgets = [10, 20, 40]
    target_funcs = [
        ("f3: (x-C)**2", f_3, C),
        ("f6: max(|x - C| - R, 0)**2", f_6, C)]

    header = f"{'Функция':<28} | {'Бюджет':<6} | {'Метод':<15} | {'N_f':<5} | {'x*':<11} | {'|x*-x_true|':<11} | {'Длина инт.'}"
    print(header)
    print("-" * len(header))

    for name, func, x_true in target_funcs:
        for N in budgets:
            b_inner = N - 1
            eps_tiny = 1e-15

            results = [
                ("Сетка", grid_search(func, a, b, e_x=eps_tiny, N=N - 2, budget=b_inner)),
                ("Дихотомия", dichotomy(func, a, b, e_x=eps_tiny, budget=b_inner)),
                ("Золотое сеч.", golden_section(func, a, b, e_x=eps_tiny, budget=b_inner)),
                ("Фибоначчи", fibonacci(func, a, b, e_x=eps_tiny, budget=b_inner))]

            for m_name, res in results:
                x_hat = res["x"]
                L_final = res["interval"][1] - res["interval"][0]

                if "f6" in name:
                    if C - R <= x_hat <= C + R:
                        err = 0.0
                    else:
                        err = min(abs(x_hat - (C - R)), abs(x_hat - (C + R)))
                else:
                    err = abs(x_hat - x_true)

                print(
                    f"{name:<28} | {N:<6} | {m_name:<15} | {res['N_f']:<5} | "
                    f"{x_hat:<11.6f} | {err:<11.2e} | {L_final:.2e}")
        print("-" * len(header))


def graph_new(x, y, name_title, label, color, xlabel="X", ylabel="Y", log_x=False, log_y=False, show=False, linestyle="-"):
    if not plt.fignum_exists(1):
        plt.figure(1, (9, 6), facecolor="white", edgecolor="purple")
    plt.plot(x, y, color=color, linestyle=linestyle, linewidth=1.8, marker="o", label=label)
    if log_x:
        plt.xscale("log")
    if log_y:
        plt.yscale("log")
    plt.title(name_title)
    plt.grid(True, which="both")
    plt.xlabel(xlabel)
    plt.ylabel(ylabel)
    plt.legend()
    if show:
        plt.show()


def calc_errors(idx, x_hat, f_hat, x_true, f_true):
    if idx == 5:
        if C - R <= x_hat <= C + R:
            ex = 0.0
        else:
            ex = min(abs(x_hat - (C - R)), abs(x_hat - (C + R)))
    else:
        ex = abs(x_hat - x_true)
    ef = abs(f_hat - f_true)
    return ex, ef


def four_4():
    names = ["f1: x", "f2: -x", "f3: (x-C)**2", "f4: |x-C|", "f5: (x-C)**4", "f6: max(|x - C| - R, 0)**2"]
    x_trues = [a, b, C, C, C, C]
    f_trues = [f(xt) for f, xt in zip(funcs, x_trues)]
    w = 28

    methods_list = ["Сетка", "Дихотомия", "Золотое сеч.", "Фибоначчи"]
    data_acc = {m: [] for m in methods_list}
    data_bud = {m: [] for m in methods_list}

    print("=== ТАБЛИЦА 1: ЗАДАННАЯ ТОЧНОСТЬ ===")
    header1 = (f"{'Функция':<{w}} | {'eps_x':<6} | {'Метод':<14} | {'N_f':<7} | "
               f"{'Длина L':<9} | {'x_hat':<10} | {'E_x':<9} | {'E_f':<9} | {'Причина'}")
    print(header1)
    print("-" * len(header1))

    for idx, func in enumerate(funcs):
        for e_x in E_x:
            N_grid = math.ceil((b - a) / e_x)
            results = [
                ("Сетка", grid_search(func, a, b, e_x, N=N_grid, budget=10**5)),
                ("Дихотомия", dichotomy(func, a, b, e_x)),
                ("Золотое сеч.", golden_section(func, a, b, e_x)),
                ("Фибоначчи", fibonacci(func, a, b, e_x)),
            ]
            for m_name, res in results:
                if idx == 2:
                    data_acc[m_name].append((e_x, res["N_f"]))

                if res["x"] is None:
                    L_s, x_s, ex_s, ef_s = "-", "-", "-", "-"
                else:
                    L_val = res["interval"][1] - res["interval"][0]
                    ex, ef = calc_errors(idx, res["x"], res["f"], x_trues[idx], f_trues[idx])
                    L_s, x_s = f"{L_val:.2e}", f"{res['x']:.6f}"
                    ex_s, ef_s = f"{ex:.2e}", f"{ef:.2e}"

                print(f"{names[idx]:<{w}} | {e_x:<6.0e} | {m_name:<14} | {res['N_f']:<7} | "
                      f"{L_s:<9} | {x_s:<10} | {ex_s:<9} | {ef_s:<9} | {res['reason']}")
        print("-" * len(header1))

    print("\n=== ТАБЛИЦА 2: ЗАДАННЫЙ БЮДЖЕТ ===")
    header2 = (f"{'Функция':<{w}} | {'Бюджет':<6} | {'Метод':<14} | {'N_f':<7} | "
               f"{'Длина L':<9} | {'x_hat':<10} | {'E_x':<9} | {'E_f':<9} | {'Причина'}")
    print(header2)
    print("-" * len(header2))

    budgets = [10, 20, 40]
    for idx in (2, 5):
        func = funcs[idx]
        for N in budgets:
            b_in = N - 1
            eps_tiny = 1e-15
            results = [
                ("Сетка", grid_search(func, a, b, e_x=eps_tiny, N=N - 2, budget=b_in)),
                ("Дихотомия", dichotomy(func, a, b, e_x=eps_tiny, budget=b_in)),
                ("Золотое сеч.", golden_section(func, a, b, e_x=eps_tiny, budget=b_in)),
                ("Фибоначчи", fibonacci(func, a, b, e_x=eps_tiny, budget=b_in)),
            ]
            for m_name, res in results:
                L_val = res["interval"][1] - res["interval"][0]
                ex, ef = calc_errors(idx, res["x"], res["f"], x_trues[idx], f_trues[idx])
                if idx == 2:
                    data_bud[m_name].append((res["N_f"], L_val, ex, ef))

                print(f"{names[idx]:<{w}} | {N:<6} | {m_name:<14} | {res['N_f']:<7} | "
                      f"{L_val:<9.2e} | {res['x']:<10.6f} | {ex:<9.2e} | {ef:<9.2e} | {res['reason']}")
        print("-" * len(header2))

    colors = ["blue", "orange", "indigo", "yellow"]

    for i, m_name in enumerate(methods_list):
        pts = data_acc[m_name]
        graph_new(
            x=[p[0] for p in pts],
            y=[p[1] for p in pts],
            name_title="Зависимость числа вычислений N_f от точности eps_x",
            label=m_name,
            color=colors[i],
            xlabel="Требуемая точность eps_x",
            ylabel="Число вычислений N_f",
            log_x=True,
            log_y=True,
            show=(i == len(methods_list) - 1),
            linestyle = "--" if m_name == "Фибоначчи" else "-")

    for i, m_name in enumerate(methods_list):
        pts = data_bud[m_name]
        graph_new(
            x=[p[0] for p in pts],
            y=[p[1] for p in pts],
            name_title="Зависимость длины интервала L от затрат N_f (f3)",
            label=m_name,
            color=colors[i],
            xlabel="Затраты N_f",
            ylabel="Длина интервала L",
            log_y=True,
            show=(i == len(methods_list) - 1),
            linestyle = "--" if m_name == "Фибоначчи" else "-")

    for i, m_name in enumerate(methods_list):
        pts = data_bud[m_name]
        graph_new(
            x=[p[0] for p in pts],
            y=[max(p[2], 1e-16) for p in pts],
            name_title="Зависимость ошибки E_x от затрат N_f (f3)",
            label=m_name,
            color=colors[i],
            xlabel="Затраты N_f",
            ylabel="Ошибка E_x",
            log_y=True,
            show=(i == len(methods_list) - 1),
            linestyle = "--" if m_name == "Фибоначчи" else "-")


def four_5():
    print("=== ОТВЕТЫ НА КОНТРОЛЬНЫЕ ВОПРОСЫ 4.5 ===\n")

    questions_and_answers = [
        (
            "1. Почему одинаковое число итераций не означает одинаковые затраты?",
            "Затраты измеряются числом вычислений функции N_f, а не числом итераций цикла:\n"
            "  - Золотое сечение и Фибоначчи делают 1 новое вычисление за итерацию (переиспользуют вторую точку).\n"
            "  - Дихотомия делает 2 новых вычисления за итерацию.\n"
            "  - Одношаговый сеточный метод делает все N_f вычислений за 1 проход."),
        (
            "2. Совпадает ли лучший метод по E_x с лучшим по E_f?",
            "Не всегда:\n"
            "  - На плато (f6) любой метод, попавший в [C - R, C + R], дает идеальный E_f = 0 при разных x_hat.\n"
            "  - На пологих функциях (f5 = (x-C)**4) из-за машинного нуля (< 1e-16) E_f обнуляется раньше, чем E_x.\n"
            "  - Узел сетки или дихотомии может случайно попасть ближе к минимуму на конкретном шаге, хотя гарантированная длина интервала L у золотого сечения и Фибоначчи меньше."),
        (
            "3. Что меняется при известном заранее бюджете N?",
            "  - Условие остановки меняется с достижения точности (L <= 2*eps_x) на исчерпание лимита вычислений (N_f <= N).\n"
            "  - Метод Фибоначчи становится строго оптимальным: индекс n = N - 2 выбирается точно под бюджет без округления.\n"
            "  - Сеточный метод строит максимально плотную сетку на N - 1 узел вместо шага под eps_x (избегая превышения лимита).\n"
            "  - Дихотомия при нечетном остатке бюджета не начинает последний шаг и оставляет 1 неиспользованный вызов."),
        (
            "4. Как на проверку ответа влияет отрезок минимумов (функция f6)?",
            "  - Внутри плато [C - R, C + R] значения f(c) = f(d) = 0 равны; из-за условия (fc <= fd) методы сдвигаются к левой границе плато (x (+-)= -0.03), а не к центру C = 0.37.\n"
            "  - Ошибку E_x нужно считать как расстояние до ближайшей границы отрезка [C - R, C + R] (0 внутри отрезка), иначе |x_hat - C| даст ложную ошибку (+-)=0.4.\n"
            "  - Главным критерием качества ответа становится ошибка по значению функции E_f = |f(x_hat) - f*| (+-)= 0.")]

    for title, text in questions_and_answers:
        print(title)
        print(text)
        print("-" * 80)


g_x  = lambda x: np.minimum((x - 1.2) ** 2, (x + 0.8) ** 2 + 0.15)
def five_1():
    points = [(a, b), (h, k)]
    colors = ["indigo", "red"]

    vertices = [-0.8, 1.2]
    x_cross = (1.2 ** 2 - (0.8 ** 2 + 0.15)) / (2 * (1.2 + 0.8))

    for i, (left, right) in enumerate(points):
        graph(left, right, g_x, f"g(x) на [{left}, {right}]", "g(x) = min((x-1.2)**2, (x+0.8)**2+0.15)", 70, colors[i])

        candidates = [left, right] + [v for v in vertices if left <= v <= right]
        vals = [g_x(x) for x in candidates]
        best_idx = int(np.argmin(vals))
        x_star, g_star = candidates[best_idx], vals[best_idx]

        xs = np.linspace(left, right, 200)
        ys = g_x(xs)
        violation = None
        for j in range(len(xs) - 1):
            if xs[j + 1] <= x_star and ys[j] < ys[j + 1]:
                violation = (xs[j], ys[j], xs[j + 1], ys[j + 1])
                break
            if xs[j] >= x_star and ys[j] > ys[j + 1]:
                violation = (xs[j], ys[j], xs[j + 1], ys[j + 1])
                break

        print(f"=== Отрезок [{left}, {right}] ===")
        print(f"Кандидаты: {candidates} -> значения: {[round(float(v), 4) for v in vals]}")
        print(f"Глобальный минимум: x* = {x_star}, g(x*) = {g_star:.4f}")
        print(f"Точка стыка парабол x_cross = {x_cross:.4f} ({'внутри отрезка' if left < x_cross < right else 'вне отрезка'})")
        if violation:
            x1, y1, x2, y2 = violation
            print(f"Унимодальность нарушена: при x1={x1:.3f} < x2={x2:.3f} < x*={x_star}, g(x1)={y1:.4f} < g(x2)={y2:.4f}\n")
        else:
            print("Унимодальность сохраняется: на всем отрезке функция монотонна до и после x*.\n")


def five_2():
    e_x = 1e-4
    x_star = 1.2
    intervals = [(a, b), (h, k)]

    for left, right in intervals:
        print(f"Отрезок [{left}, {right}], точность eps_x = {e_x}")

        N_grid = math.ceil((right - left) / e_x)
        methods = [
            ("Сетка", grid_search(g_x, left, right, e_x, N=N_grid, budget=10**5)),
            ("Дихотомия", dichotomy(g_x, left, right, e_x)),
            ("Золотое сеч.", golden_section(g_x, left, right, e_x)),
            ("Фибоначчи", fibonacci(g_x, left, right, e_x))]

        header = f"{'Метод':<15} | {'N_f':<7} | {'x_hat':<10} | {'g(x_hat)':<10} | {'|x_hat - 1.2|':<13} | {'Итог'}"
        print(header)
        print("-" * len(header))
        for m_name, res in methods:
            err = abs(res["x"] - x_star)
            status = "глобальный min" if err <= 2 * e_x else "локальный min (-0.8)"
            print(f"{m_name:<15} | {res['N_f']:<7} | {res['x']:<10.6f} | {res['f']:<10.6f} | {err:<13.2e} | {status}")
        print()

        for m_name, res in methods:
            if "history" not in res:
                continue

            hist = res["history"]
            print(f"--- История интервалов: {m_name} (всего шагов: {len(hist)}) ---")

            lost_step = None
            for step, (ak, bk, ck, dk) in enumerate(hist, start=1):
                gc, gd = float(g_x(ck)), float(g_x(dk))
                if gc <= gd:
                    new_a, new_b = ak, dk
                    cmp_str = f"g({ck:.4f}) = {gc:.4f} <= g({dk:.4f}) = {gd:.4f} -> отбросили правую часть [{dk:.4f}, {bk:.4f}]"
                else:
                    new_a, new_b = ck, bk
                    cmp_str = f"g({ck:.4f}) = {gc:.4f} > g({dk:.4f}) = {gd:.4f} -> отбросили левую часть [{ak:.4f}, {ck:.4f}]"

                if step <= 3 or step == len(hist):
                    print(f"  Шаг {step:2d}: [{ak:7.4f}, {bk:7.4f}] | c={ck:7.4f}, d={dk:7.4f} -> [{new_a:7.4f}, {new_b:7.4f}]")

                if lost_step is None and (ak <= x_star <= bk) and not (new_a <= x_star <= new_b):
                    lost_step = (step, ak, bk, ck, dk, cmp_str)

            if lost_step:
                step, ak, bk, ck, dk, cmp_str = lost_step
                print(f"  Глобальный минимум x* = {x_star} исключен на шаге {step}:")
                print(f"  Интервал до шага: [{ak:.4f}, {bk:.4f}]")
                print(f"  Причина (сравнение): {cmp_str}")
            else:
                print(f"  Глобальный минимум x* = {x_star} сохранен на всех шагах.")
            print()


def five_3():
    e_x = 1e-4
    x_star = 1.2
    g_star = float(g_x(x_star))
    intervals = [(a, b), (h, k)]

    print("=== Сопоставление длины интервала L с ошибками E_x и E_f (пункт 5.3) ===\n")

    for left, right in intervals:
        print(f"Отрезок [{left}, {right}] (заданная точность eps_x = {e_x}):")
        header = f"{'Метод':<15} | {'Длина L':<10} | {'L / 2':<10} | {'E_x':<10} | {'E_f':<10} | {'Выполнено E_x <= L/2?'}"
        print(header)
        print("-" * len(header))

        N_grid = math.ceil((right - left) / e_x)
        methods = [
            ("Сетка", grid_search(g_x, left, right, e_x, N=N_grid, budget=10**5)),
            ("Дихотомия", dichotomy(g_x, left, right, e_x)),
            ("Золотое сеч.", golden_section(g_x, left, right, e_x)),
            ("Фибоначчи", fibonacci(g_x, left, right, e_x))]

        for m_name, res in methods:
            l_bound, r_bound = res["interval"]
            L_val = r_bound - l_bound
            ex = abs(res["x"] - x_star)
            ef = abs(res["f"] - g_star)
            ok = "Да" if ex <= L_val / 2 + 1e-12 else "Нет (ложный min)"
            print(f"{m_name:<15} | {L_val:<10.2e} | {L_val/2:<10.2e} | {ex:<10.2e} | {ef:<10.2e} | {ok}")
        print()

    print("=== Выводы по результатам ===")
    print("1. Сопоставление L с E_x и E_f:")
    print("   - На [0.5, 2] (унимодальный случай): гарантированная оценка E_x <= L/2 <= eps_x строго выполняется")
    print("     для всех методов (L (+-)= 1.5e-4, E_x <= 7.5e-5, E_f (+-)= 1e-9).")
    print("   - На [-2, 2] (нарушена унимодальность): формально критерий остановки сработал и интервал сжался")
    print("     до L (+-)= 1.5e-4, но фактические ошибки огромны: E_x = 2.00 (расстояние между -0.8 и 1.2),")
    print("     а E_f = 0.15. Малая длина итогового интервала L гарантирует точность только при унимодальности.\n")

    print("2. Почему случайный успех не доказывает применимость метода к неунимодальным функциям:")
    print("   - Последовательные методы (дихотомия, золотое сечение, Фибоначчи) принимают решение об отбрасывании")
    print("     части отрезка только по двум точкам c и d, опираясь на теорему об унимодальности.")
    print("   - Попадание в глобальный минимум на отдельной неунимодальной функции (например, если бы впадина 1.2")
    print("     была левее или шире, или пробные точки c, d удачно легли на её склоны) - это случайное")
    print("     совпадение геометрии функции и сетки шагов, а не свойство алгоритма.")
    print("   - При сдвиге отрезка или сужении области притяжения глобального минимума пробные точки «перешагнут»")
    print("     его, и метод гарантированно сойдется к ложному локальному минимуму.")


def six_1():
    A, B = 10.0, 5.0
    eps = 1e-4
    xs = np.linspace(a, b, 100)

    print("Суть: тк A > 0, умножение на A и прибавление B сохраняют знаки неравенств:")
    print("f(x1) <= f(x2)  <=>  A*f(x1) + B <= A*f(x2) + B, поэтому множество минимумов не меняется.\n")

    for name, f_orig in (("f3: (x-C)**2", f_3), ("f5: (x-C)**4", f_5)):
        f_tilde = lambda x, f=f_orig: A * f(x) + B

        order_ok = all(
            (f_orig(x1) <= f_orig(x2)) == (f_tilde(x1) <= f_tilde(x2))
            for x1 in xs for x2 in xs)

        x_min1 = xs[int(np.argmin(f_orig(xs)))]
        x_min2 = xs[int(np.argmin(f_tilde(xs)))]

        print(f"=== {name} (A = {A}, B = {B}) ===")
        print(f"Порядок сохранен: {order_ok} | минимум на сетке: {x_min1:.4f} == {x_min2:.4f}")

        for m_name, method in (("Дихотомия", dichotomy), ("Золотое сеч.", golden_section), ("Фибоначчи", fibonacci)):
            res1 = method(f_orig, a, b, eps)
            res2 = method(f_tilde, a, b, eps)
            same_history = (res1["history"] == res2["history"])
            print(f"  {m_name:<14} | шагов: {len(res1['history']):2d} | история совпала: {same_history} | "
                  f"x_hat: {res1['x']:.6f} == {res2['x']:.6f}")
        print()


def six_2_1():
    eps = 1e-6
    A_list = (1e-12, 1.0, 1e12)
    B_list = (0.0, 1e16)

    for idx, name in ((2, "f3: (x-C)**2"), (4, "f5: (x-C)**4")):
        f_orig = funcs[idx]
        print(f"=== {name} (eps_x = {eps}) ===")
        header = f"{'A':<7} | {'B':<7} | {'N_f':<4} | {'x_hat':<12} | {'|x_hat - C|':<11} | {'Финальный интервал'}"
        print(header)
        print("-" * len(header))

        for A in A_list:
            for B in B_list:
                f_tilde = lambda x, f=f_orig, A=A, B=B: A * f(x) + B
                res = golden_section(f_tilde, a, b, eps)
                l_b, r_b = res["interval"]
                err_x = abs(res["x"] - C)

                print(f"{A:<7.0e} | {B:<7.0e} | {res['N_f']:<4} | {res['x']:<12.8f} | {err_x:<11.2e} | "
                      f"[{l_b:.6f}, {r_b:.6f}]")
        print()


def exact_eval(idx, x_val, A_val, B_val):
    mp.mp.dps = 80
    x, c, A, B = mp.mpf(str(x_val)), mp.mpf(str(C)), mp.mpf(str(A_val)), mp.mpf(str(B_val))
    p = 2 if idx == 2 else 4
    return A * ((x - c) ** p) + B


def six_2_2():
    eps = 1e-6
    A_list = (1e-12, 1.0, 1e12)
    B_list = (0.0, 1e16)

    for idx, name in ((2, "f3: (x-C)**2"), (4, "f5: (x-C)**4")):
        f_orig = funcs[idx]
        ref = golden_section(f_orig, a, b, eps)
        print(f"=== Проверка округлений для {name} ===")

        for A in A_list:
            for B in B_list:
                f_tilde = lambda x, f=f_orig, A=A, B=B: A * f(x) + B
                res = golden_section(f_tilde, a, b, eps)

                diff_step = None
                for step, (h_ref, h_cur) in enumerate(zip(ref["history"], res["history"]), start=1):
                    if h_ref != h_cur:
                        diff_step = step
                        break

                if diff_step is None:
                    print(f"A={A:.0e}, B={B:.0e}: сбоев нет (история полностью совпадает с эталоном)")
                else:
                    bad_step = diff_step - 1
                    ak, bk, ck, dk = res["history"][bad_step - 1]
                    fc_fl, fd_fl = f_tilde(ck), f_tilde(dk)
                    fc_mp, fd_mp = exact_eval(idx, ck, A, B), exact_eval(idx, dk, A, B)

                    print(f"A={A:.0e}, B={B:.0e}: сбой сравнения на шаге {bad_step} (c={ck:.8f}, d={dk:.8f})")
                    print(f"   float64  : f(c)={fc_fl:.17e}, f(d)={fd_fl:.17e} -> fc <= fd: {fc_fl <= fd_fl}")
                    print(f"   mpmath 80: fc <= fd: {fc_mp <= fd_mp} (истинная разность f(d)-f(c) = {float(fd_mp - fc_mp):.3e})")
        print()


def six_3():
    A, B = np.float64(1.0), np.float64(1e16)
    f_tilde = lambda x: A * f_3(x) + B
    res = golden_section(f_tilde, a, b, 1e-6)
    x_hat = res["x"]

    print("=== Оценка точности по исходной f vs смещенной f_tilde (пункт 6.3) ===")
    print(f"Пример для f3 при A = 1, B = 1e16:")
    print(f"  Найденная точка x_hat = {x_hat:.8f} (истинный минимум C = {C})")
    print(f"  Наивная ошибка по смещенной |f_tilde(x_hat) - f_tilde(C)| = {abs(f_tilde(x_hat) - f_tilde(C)):.2e}  <- ложный ноль из-за округления")
    print(f"  Реальная ошибка по исходной |f3(x_hat) - f3(C)|           = {abs(f_3(x_hat) - f_3(C)):.2e}  <- истинная погрешность\n")

    print("=== Вывод: математическая инвариантность vs машинный счет ===")
    print("1. Почему оценивать нужно по исходной f(x):")
    print("   При вычитании близких больших чисел ((+-)=1e16) в float64 происходит катастрофическая")
    print("   потеря значащих цифр: разность |f_tilde(x_hat) - f_tilde(C)| обнуляется, скрывая")
    print("   реальное отклонение найденной точки от минимума.")
    print("2. Отличие теории от машинного счета:")
    print("   - В точной математике преобразование A*f(x) + B (A > 0) сохраняет порядок значений,")
    print("     поэтому методы сравнения строго инвариантны к масштабу и сдвигу.")
    print("   - В машинной арифметике (float64) большой сдвиг B поглощает малые приращения f(x),")
    print("     а малый масштаб A уводит их в машинный ноль. Значения f_tilde(c) и f_tilde(d)")
    print("     становятся равными, инвариантность нарушается, и метод сдвигается влево (из-за fc <= fd).")


def brent_search(f, a, b, e_x=1e-4, budget=float("inf"), verbose=True):
    GOLDEN = (3.0 - 5.0 ** 0.5) / 2.0
    nf = 0

    def F(val):
        nonlocal nf
        nf += 1
        return f(val)

    F(a), F(b)
    x = w = v = a + GOLDEN * (b - a)
    fx = fw = fv = F(x)

    d = 0.0
    e_prev = 0.0
    steps = []
    reason = "точность"

    while max(x - a, b - x) > e_x:
        if nf + 1 > budget:
            reason = "бюджет"
            break

        denom = (w - x) * (v - x) * (v - w)
        use_parabolic = False
        step_p = 0.0

        if denom != 0.0:
            b_coef = ((v - x) ** 2 * (fw - fx) - (w - x) ** 2 * (fv - fx)) / denom
            c_coef = ((w - x) * (fv - fx) - (v - x) * (fw - fx)) / denom

            if c_coef > 0.0:
                step_p = -b_coef / (2.0 * c_coef)
                u_cand = x + step_p

                if (a + 1e-12 < u_cand < b - 1e-12) and (abs(step_p) < 0.5 * abs(e_prev)):
                    use_parabolic = True

        if use_parabolic:
            e_prev = d
            d = step_p
            step_type = "parabolic"
        else:
            e_prev = (b - x) if x < 0.5 * (a + b) else (a - x)
            d = GOLDEN * e_prev
            step_type = "golden"

        u = x + d
        fu = F(u)
        steps.append((u, step_type))

        if fu <= fx:
            if u < x:
                b = x
            else:
                a = x
            v, fv = w, fw
            w, fw = x, fx
            x, fx = u, fu
        else:
            if u < x:
                a = u
            else:
                b = u
            if fu <= fw or w == x:
                v, fv = w, fw
                w, fw = u, fu
            elif fu <= fv or v == x or v == w:
                v, fv = u, fu

    if verbose:
        print(f"Найденный минимум x* = {x:.6f}")
        print(f"Значение f(x*)     = {fx:.2e}")
        print(f"Финальный интервал = ({a:.6f}, {b:.6f})")
        print(f"Число вычислений   = {nf}")
        print(f"Причина остановки  = {reason}\n")
        print("История принятых шагов:")
        for i, (u_val, st_type) in enumerate(steps, start=1):
            print(f"  Шаг {i}: u = {u_val:.6f} ({st_type})")

    return {
        "x": x,
        "f": fx,
        "interval": (a, b),
        "N_f": nf,
        "reason": reason,
        "steps": steps}


def seven_3():
    target_funcs = (
        ("f3: (x-C)**2", f_3),
        ("f4: |x-C|", f_4),
        ("f5: (x-C)**4", f_5))
    eps_list = (1e-4, 1e-6)

    print("=== Сравнение метода Брента и золотого сечения ===")
    header = f"{'Функция':<13} | {'eps_x':<6} | {'Метод':<15} | {'N_f':<4} | {'E_x = |x-C|':<11} | {'E_f':<10} | {'Шаги (par / gold)'}"
    print(header)
    print("-" * len(header))

    for name, func in target_funcs:
        f_true = func(C)
        for eps in eps_list:
            res_g = golden_section(func, a, b, eps)
            res_b = brent_search(func, a, b, eps, verbose=False)

            n_par = sum(1 for _, t in res_b["steps"] if t == "parabolic")
            n_gld = sum(1 for _, t in res_b["steps"] if t == "golden")

            for m_name, res, info in (
                ("Золотое сеч.", res_g, "-"),
                ("Метод Брента", res_b, f"{n_par} / {n_gld}")):
                ex = abs(res["x"] - C)
                ef = abs(res["f"] - f_true)
                print(f"{name:<13} | {eps:<6.0e} | {m_name:<15} | {res['N_f']:<4} | {ex:<11.2e} | {ef:<10.2e} | {info}")
        print("-" * len(header))

    print("\n=== Пояснение по критерию остановки и результатам ===")
    print("1. Фактический критерий остановки в brent_search: max(x - a, b - x) <= eps_x.")
    print("   Так как истинный минимум x* гарантированно лежит внутри [a, b], расстояние от лучшей")
    print("   точки x до любого края отрезка не больше eps_x, поэтому гарантия |x - x*| <= eps_x сохраняется.")
    print("2. Почему нельзя приписывать эту гарантию остановке по малости шага (|u - x| <= eps_x):")
    print("   На пологих функциях (как f5 = (x-C)**4) парабола может предложить крошечный шаг |u - x| <= eps_x,")
    print("   когда реальный отрезок неопределенности [a, b] и ошибка |x - C| еще на порядки больше eps_x.")
    print("3. Сравнение эффективности:")
    print("   - На гладкой f3 парабола почти сразу перехватывает управление -> Брент быстрее в 3-4 раза ((+-)=7-8 вычислений против (+-)=25-35).")
    print("   - На негладкой f4 (излом в минимуме) парабола неточна, срабатывают защиты и метод переключается на золотое сечение.")
    print("   - На пологой f5 вблизи минимума значения упираются в машинный ноль, но защиты не дают методу зациклиться.")
