from math import sqrt  # Импорт функции квадратного корня
import matplotlib.pyplot as plt  # Импорт библиотеки для построения графиков
import numpy as np     # Для векторных операций
from pathlib import Path


def simulate():
    """Время, давление в атм, расход и скорость бака в исходной модели."""
    # Исходные параметры
    g = 9.807               # Ускорение свободного падения (м/с²)
    R = 29.27               # Газовая постоянная для конкретного газа (Дж/(кг·К))
    T = 280                 # Температура газа (К)
    k = 1.4                 # Адиабатический показатель (Cp/Cv)
    V1 = 1                  # Объём сосуда (м³)
    p1 = 200                # Начальное давление (атм)
    p2 = 1e-5               # Конечное давление (атм) для 3 задачи
    d = 5                   # Диаметр отверстия (см)
    pi = 3.14               # Приближённое значение числа π
    M = 0.029                  # Молярная масса газа (кг/моль)
    mass_metal = 10**3      # Масса конструкции (кг)

    # Списки для хранения результатов
    list_Gm = []     # Список массового расхода
    list_p1 = []     # Список давлений внутри сосуда
    list_t = []      # Список времени

    # Преобразование единиц
    d = d * (10**(-2))                  # Перевод диаметра из см в м
    p1 = p1 * 0.101 * (10**6)           # Перевод давления p1 из атм в Па
    p2 = p2 * 0.101 * (10**6)           # Перевод давления p2 из атм в Па

    # Площадь отверстия (м²)
    F = (pi * (d**2)) / 4

    # Критическое отношение давления (для расчёта массового расхода)
    sig_krit = (2 / (k + 1))**(k / (k - 1))

    t = 0  # Начальное время
    delta_t = 0.01
    # Цикл выполняется, пока давление внутри (p1) выше давления снаружи (p2)
    while p1 > p2:
        sig = p2 / p1  # Отношение давлений

        # Расчёт функции φ (phi), зависящей от режима истечения (дозвуковой/звуковой)
        if sig > sig_krit:
            phi = sqrt(sig**(2/k) - sig**((k+1)/k))
        else:
            phi = sqrt(sig_krit**(2/k) - sig_krit**((k+1)/k))

        # Расчёт массового расхода (Gm)
        Gm = sqrt((2 * k * g) / (k - 1)) * ((F * p1 * phi) / (sqrt(R * T)))

        # Обновление давления p1 с учётом ушедшего газа
        p1 = p1 - Gm * k * R * T / V1 * delta_t *10

        # Сохранение значений в списки
        list_Gm.append(Gm)
        list_p1.append(p1)
        list_t.append(t)
        # Инкремент времени (шаг 0.01 сек)
        t += delta_t

    # --- Переводим в numpy-массивы ---
    t_array = np.array(list_t)
    p1_array = np.array(list_p1)
    Gm_array = np.array(list_Gm)

    # В исходной модели здесь используется последнее давление цикла.
    ro_0 = p1 * M / (R * T)

    # Опорная масса системы в исходной модели
    mass_0 = ro_0 * V1 + mass_metal

    # --- Векторные вычисления ---
    ro_array = p1_array * M / (R * T)               # Плотность
    v_e_array = Gm_array / (ro_array * F)           # Скорость истечения
    mass_f_array = mass_0 - ((ro_0 - ro_array) * V1)  # Масса системы
    v_array = v_e_array * np.log(mass_0 / mass_f_array)  # Формула Циолковского

    idx = np.argmax(v_array)
    v_array = v_array[:idx+1]
    v_array = v_array + abs(v_array[0])  # Начальная скорость

    return t_array, p1_array / (0.101 * 10**6), Gm_array, v_array


def main():
    results_dir = Path(__file__).resolve().parents[1] / "Results"
    results_dir.mkdir(exist_ok=True)
    time, pressure, flow, velocity = simulate()
    plots = [
        (flow, "Массовый расход воздуха", "Gₘ, значение модели", "mass_flow_vs_time.png"),
        (pressure, "Давление в баке", "Давление, атм", "pressure_vs_time.png"),
        (velocity, "Скорость бака в невесомости", "Скорость, м/с", "velocity_vs_time.png"),
    ]
    for series, title, label, filename in plots:
        fig, ax = plt.subplots(figsize=(9, 4.5), layout="constrained")
        ax.plot(time[:len(series)], series, color="#007c79", linewidth=2.3)
        ax.set(title=title, xlabel="Время, с", ylabel=label)
        ax.grid(color="#d9e3ed")
        ax.set_axisbelow(True)
        ax.margins(x=0)
        fig.savefig(results_dir / filename, dpi=190)
        plt.show()
        plt.close(fig)


if __name__ == "__main__":
    main()
