#include <iostream>
#include <vector>
#include <algorithm>
#include <cmath>
#include <ctime>
#include <string>
#include <sstream>
#define cimg_display 0
#include "CImg.h"

using namespace std;
using namespace cimg_library;

struct Params
{
    int chromosome_length = 3;
    int population_size = 10;
    double pc = 0.7;
    double pm = 0.2;
    int generations = 50;
    int selection_pairs = 6;
};

Params params;

struct Specimen
{
    vector<short> chromosome;
    int x = 0;
    int value = 0;
    Specimen() : chromosome(3, 0) {}
};

int Function(int x)
{
    return x * x - 5 * x + 6;
}

void createPiecewiseCurve(const vector<int>& number)
{
    if (number.empty()) return;

    int x_min = 1;
    int x_max = number.size();

    double y_min = *min_element(number.begin(), number.end());
    double y_max = *max_element(number.begin(), number.end());

    if (y_min == y_max) y_max += 1;

    // небольшой отступ сверху как у "нормальных" графиков
    y_max *= 1.1;

    CImg<unsigned char> image(1200, 800, 1, 3, 255);

    const unsigned char black[] = { 0,0,0 };
    const unsigned char blue[] = { 0,0,255 };
    const unsigned char red[] = { 255,0,0 };
    const unsigned char gray[] = { 200,200,200 };

    int left = 150;
    int right = 50;
    int top = 60;
    int bottom = 100;

    int gw = image.width() - left - right;
    int gh = image.height() - top - bottom;

    auto tx = [&](double x)
        {
            return left + (int)((x - x_min) / (x_max - x_min) * gw);
        };

    auto ty = [&](double y)
        {
            return image.height() - bottom - (int)((y - y_min) / (y_max - y_min) * gh);
        };

    // ================= ОСИ =================
    image.draw_line(left, image.height() - bottom,
        image.width() - right, image.height() - bottom, black);

    image.draw_line(left, image.height() - bottom,
        left, top, black);

    // ================= СЕТКА X =================
    int x_ticks = 10;
    for (int i = 0; i <= x_ticks; i++)
    {
        double x_val = x_min + i * (x_max - x_min) / x_ticks;
        int x = tx(x_val);

        image.draw_line(x, image.height() - bottom, x, top, gray);

        stringstream ss;
        ss << (int)x_val;

        image.draw_text(x - 10,
            image.height() - bottom + 10,
            ss.str().c_str(),
            black, 1, 10);
    }

    // ================= СЕТКА Y =================
    int y_ticks = 10;
    for (int i = 0; i <= y_ticks; i++)
    {
        double y_val = y_min + i * (y_max - y_min) / y_ticks;
        int y = ty(y_val);

        image.draw_line(left, y, image.width() - right, y, gray);

        stringstream ss;
        ss << (int)y_val;

        image.draw_text(left - 40,
            y - 7,
            ss.str().c_str(),
            black, 1, 10);
    }

    for (size_t i = 1; i < number.size(); i++)
    {
        image.draw_line(tx(i), ty(number[i - 1]),
            tx(i + 1), ty(number[i]),
            blue);
    }

    // ================= ТОЧКИ =================
    for (size_t i = 0; i < number.size(); i++)
    {
        int x = tx(i + 1);
        int y = ty(number[i]);

        if (i == number.size() - 1)
            image.draw_circle(x, y, 7, red);
        else
            image.draw_circle(x, y, 5, blue);
    }

    // ================= ПОДПИСИ =================
    image.draw_text(image.width() / 2 - 120, image.height() - 40,
        "Generation number", black, 1, 18);

    image.draw_text(20, 20,
        "Best fitness by generation", black, 1, 18);

    image.save("genetic_algorithm_graph.bmp");
    cout << "Graph saved to genetic_algorithm_graph.bmp\n";
}

// ===================== КОДИРОВАНИЕ =====================
vector<short> ToBinary(int x)
{
    vector<short> chrom(params.chromosome_length, 0);
    for (int i = params.chromosome_length - 1; i >= 0; --i)
    {
        chrom[i] = x % 2;
        x /= 2;
    }
    return chrom;
}

int ToDecimal(const vector<short>& chrom)
{
    int x = 0;
    for (short b : chrom) x = x * 2 + b;
    return x;
}

Specimen CreateSpecimen(int x)
{
    Specimen s;
    s.x = x;
    s.value = Function(x);
    s.chromosome = ToBinary(x);
    return s;
}

// ===================== ИНИЦИАЛИЗАЦИЯ =====================
void Blanket_generation(vector<Specimen>& pop)
{
    int vals[] = { 3,4,5,6,7 };
    for (int i = 0; i < params.population_size; i++)
        pop[i] = CreateSpecimen(vals[i % 5]);
}

void Shotgun_generation(vector<Specimen>& pop)
{
    for (int i = 0; i < params.population_size; i++)
        pop[i] = CreateSpecimen(3 + rand() % 5);
}

// ===================== СЕЛЕКЦИЯ =====================
vector<pair<int, int>> Scaling_selection(const vector<Specimen>& pop)
{
    vector<pair<int, int>> pairs;
    vector<double> prob(params.population_size, 0.0);
    double sum = 0.0;
    for (const auto& s : pop) sum += 1.0 / (1.0 + s.value);

    prob[0] = (1.0 / (1.0 + pop[0].value)) / sum;
    for (int i = 1; i < (int)pop.size(); i++)
        prob[i] = prob[i - 1] + (1.0 / (1.0 + pop[i].value)) / sum;

    for (int i = 0; i < params.selection_pairs; i++)
    {
        double r1 = (double)rand() / RAND_MAX;
        double r2 = (double)rand() / RAND_MAX;
        int p1 = 0, p2 = 0;
        for (int j = 0; j < (int)pop.size(); j++)
        {
            if (r1 <= prob[j]) { p1 = j; break; }
        }
        for (int j = 0; j < (int)pop.size(); j++)
        {
            if (r2 <= prob[j]) { p2 = j; break; }
        }
        if (p1 == p2) p2 = (p2 + 1) % pop.size();
        pairs.emplace_back(p1, p2);
    }
    return pairs;
}

vector<pair<int, int>> Inbreeding_selection(const vector<Specimen>& pop)
{
    vector<pair<int, int>> pairs;
    for (int i = 0; i < params.selection_pairs; i++)
    {
        int p1 = rand() % pop.size();
        int p2 = p1;
        int min_dist = INT_MAX;
        for (int j = 0; j < (int)pop.size(); j++)
        {
            if (j == p1) continue;
            int d = abs(pop[p1].x - pop[j].x);
            if (d < min_dist) { min_dist = d; p2 = j; }
        }
        pairs.emplace_back(p1, p2);
    }
    return pairs;
}

// ===================== КРОССОВЕРЫ =====================
void Two_point_crossing_over(const vector<pair<int, int>>& parents, const vector<Specimen>& pop, vector<Specimen>& offspring)
{
    for (auto& pr : parents) {
        if ((double)rand() / RAND_MAX > params.pc) continue;
        vector<short> p1 = pop[pr.first].chromosome;
        vector<short> p2 = pop[pr.second].chromosome;
        int cut1 = 1 + rand() % (params.chromosome_length - 2);
        int cut2 = cut1 + rand() % (params.chromosome_length - cut1);
        vector<short> c1 = p1, c2 = p2;
        for (int i = cut1; i <= cut2; i++) { c1[i] = p2[i]; c2[i] = p1[i]; }
        int x1 = ToDecimal(c1), x2 = ToDecimal(c2);
        if (x1 >= 3 && x1 <= 7) offspring.push_back(CreateSpecimen(x1));
        if (x2 >= 3 && x2 <= 7) offspring.push_back(CreateSpecimen(x2));
    }
}

void Golden_crossing_over(const vector<pair<int, int>>& parents, const vector<Specimen>& pop, vector<Specimen>& offspring)
{
    int cut = max(1, (int)round(0.618 * params.chromosome_length));
    for (auto& pr : parents) {
        if ((double)rand() / RAND_MAX > params.pc) continue;
        vector<short> p1 = pop[pr.first].chromosome;
        vector<short> p2 = pop[pr.second].chromosome;
        vector<short> c1 = p1, c2 = p2;
        for (int i = cut; i < params.chromosome_length; i++) { c1[i] = p2[i]; c2[i] = p1[i]; }
        int x1 = ToDecimal(c1), x2 = ToDecimal(c2);
        if (x1 >= 3 && x1 <= 7) offspring.push_back(CreateSpecimen(x1));
        if (x2 >= 3 && x2 <= 7) offspring.push_back(CreateSpecimen(x2));
    }
}

void Ordered_crossing_over(const vector<pair<int, int>>& parents, const vector<Specimen>& pop, vector<Specimen>& offspring)
{
    for (auto& pr : parents) {
        if ((double)rand() / RAND_MAX > params.pc) continue;
        vector<short> p1 = pop[pr.first].chromosome;
        vector<short> p2 = pop[pr.second].chromosome;
        int cut = 1 + rand() % (params.chromosome_length - 1);

        vector<short> c1(params.chromosome_length, -1);
        for (int i = 0; i < cut; i++) c1[i] = p1[i];
        int idx = cut;
        for (int i = 0; i < params.chromosome_length && idx < params.chromosome_length; i++) {
            bool used = false;
            for (int j = 0; j < cut; j++) if (c1[j] == p2[i]) { used = true; break; }
            if (!used) c1[idx++] = p2[i];
        }
        int x1 = ToDecimal(c1);
        if (x1 >= 3 && x1 <= 7) offspring.push_back(CreateSpecimen(x1));
    }
}

void PMX_crossing_over(const vector<pair<int, int>>& parents, const vector<Specimen>& pop, vector<Specimen>& offspring)
{
    for (auto& pr : parents) {
        if ((double)rand() / RAND_MAX > params.pc) continue;
        vector<short> p1 = pop[pr.first].chromosome;
        vector<short> p2 = pop[pr.second].chromosome;

        int start = rand() % params.chromosome_length;
        int end = start + rand() % (params.chromosome_length - start);

        vector<short> child1 = p1;
        vector<short> child2 = p2;

        for (int i = start; i <= end; ++i) {
            child1[i] = p2[i];
            child2[i] = p1[i];
        }

        int x1 = ToDecimal(child1);
        int x2 = ToDecimal(child2);
        if (x1 >= 3 && x1 <= 7) offspring.push_back(CreateSpecimen(x1));
        if (x2 >= 3 && x2 <= 7) offspring.push_back(CreateSpecimen(x2));
    }
}

// ===================== МУТАЦИИ =====================
void Simple_mutation(vector<Specimen>& pop)
{
    for (auto& s : pop) {
        if ((double)rand() / RAND_MAX > params.pm) continue;
        int pos = rand() % params.chromosome_length;
        s.chromosome[pos] = !s.chromosome[pos];
        int nx = ToDecimal(s.chromosome);
        if (nx >= 3 && nx <= 7) {
            s.x = nx; s.value = Function(nx);
        }
    }
}

void Transposition(vector<Specimen>& pop)
{
    for (auto& s : pop) {
        if ((double)rand() / RAND_MAX > params.pm) continue;
        int len = params.chromosome_length;
        int i = rand() % len;
        int j = rand() % len;
        if (i != j) swap(s.chromosome[i], s.chromosome[j]);
        int nx = ToDecimal(s.chromosome);
        if (nx >= 3 && nx <= 7) {
            s.x = nx; s.value = Function(nx);
        }
    }
}

// ===================== MAIN =====================
int main()
{
    setlocale(LC_ALL, "Russian");
    srand(time(0));

    cout << "=== Настройка параметров генетического алгоритма ===\n";
    cout << "Размер популяции: ";          cin >> params.population_size;
    cout << "Количество поколений: ";      cin >> params.generations;
    cout << "Вероятность кроссинговера: "; cin >> params.pc;
    cout << "Вероятность мутации: ";       cin >> params.pm;

    int crossover_type;
    cout << "\n=== Выбор оператора кроссинговера ===\n";
    cout << "1 - Двухточечный (B)\n";
    cout << "2 - Золотое сечение (L)\n";
    cout << "3 - Упорядочивающий (E)\n";
    cout << "4 - Частично соответствующий PMX (G)\n>> ";
    cin >> crossover_type;

    vector<Specimen> population(params.population_size);
    vector<int> best_history;

    int strategy;
    cout << "\nСтратегия начальной популяции (1 - Одеяло, 2 - Дробовик): ";
    cin >> strategy;

    if (strategy == 1) Blanket_generation(population);
    else Shotgun_generation(population);

    for (int g = 0; g < params.generations; g++)
    {
        vector<Specimen> offspring;
        auto parents1 = Scaling_selection(population);
        auto parents2 = Inbreeding_selection(population);
        parents1.insert(parents1.end(), parents2.begin(), parents2.end());

        switch (crossover_type)
        {
        case 1: Two_point_crossing_over(parents1, population, offspring); break;
        case 2: Golden_crossing_over(parents1, population, offspring); break;
        case 3: Ordered_crossing_over(parents1, population, offspring); break;
        case 4: PMX_crossing_over(parents1, population, offspring); break;
        }

        Simple_mutation(offspring);
        Transposition(offspring);

        if (offspring.empty()) continue;

        Specimen best_off = *min_element(offspring.begin(), offspring.end(),
            [](const Specimen& a, const Specimen& b) { return a.value < b.value; });

        best_history.push_back(best_off.value);

        auto worst = max_element(population.begin(), population.end(),
            [](const Specimen& a, const Specimen& b) { return a.value < b.value; });

        if (best_off.value < worst->value)
            *worst = best_off;
    }

    Specimen best = *min_element(population.begin(), population.end(),
        [](const Specimen& a, const Specimen& b) { return a.value < b.value; });

    cout << "\n=== Лучшее решение ===\n";
    cout << "x = " << best.x << endl;
    cout << "f(x) = " << best.value << endl;

    createPiecewiseCurve(best_history);

    return 0;
}