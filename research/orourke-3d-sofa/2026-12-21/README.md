# O’Rourke’s three-dimensional sofa · 21 December 2026

[Problem and series](../../../results/orourke-3d-sofa/README.md) · [Corridor and sources](../../../results/orourke-3d-sofa/SOURCES.md) · [Earlier work on attainment](../attainment/README.md) · [Source comparison](ASTRA_SOURCES.md)

**Two different thresholds arise.** The supremum of the volumes is constant for all gaps $M\ge5.32$. The exact point from which the entire class of passing bodies stays constant is $\sqrt{33}$. Smaller volumes can still be represented by different bodies when the supremum has already stabilized.

These 105 research notes are in Russian. They contain written arguments and selected arithmetic checks. The earlier Lean results on the [series at six](../../../ConjectureLab/Orourke/Distant.lean) and [transfer for $M\ge\sqrt{33}$](../../../results/orourke-3d-sofa/upper/RemoteRigidTube.lean) have their original scope. The new arguments have no claim of complete formal verification or independent external review.

## Volume bounds

A body is a nonempty compact connected subset of three-dimensional space. Both end orientations are free. Let $O(M)$ be the volume supremum with positive clearance and $V(M)$ the supremum for a continuous motion with contact allowed. The relaxed maximum $W(M)$ permits a compact connected set of legal poses containing the two endpoints. Write $V_\infty$ for the distant supremum.

| Clear length | Result | Argument |
| --- | --- | --- |
| $M\ge0$ | $1.61226<O(M)\le V(M)\le W(M)<799/300$ | [Circular arcs](sofa-arcs.md) and [longitudinal sections](sofa-fibres.md) |
| $M=0$ | $O(0)=V(0)=W(0)=V(0+)$ for the union of the three closed arms | [Zero-gap transfer](ZERO_TRANSFER.md) |
| $M\ge1.5$ | $O(M)>1.929463$ | [Covered motions](sofa-covered.md) and the [extension of Bolt’s construction](../attainment/BOLT_EXTENSION.md) |
| $M\ge3$ | $W(M)\le2.30$ | [Earlier estimate using two sections](../../../results/orourke-3d-sofa/upper/NEARBY.md) |
| $M\ge3.32$ | $O(M)\ge V_\infty$ | [Transfer between lengths](sofa-covered.md) with the [new diameter estimate](sofa-depth.md) |
| $M\ge4$ | A body of volume at least $1.924$ admitting even a relaxed passage has diameter strictly below $5.32$ | [Two chords in each section](sofa-depth.md) |
| $M\ge5.32$ | $O(M)=V(M)=W(M)=V_\infty$ with $1.929463<V_\infty\le2.19$ | [Transfer](sofa-depth.md) and [numerical bounds](../../../results/orourke-3d-sofa/README.md#numerical-bounds) |

[Compactness](STABILIZATION.md) puts the infimum of sufficient lengths for volume stabilization strictly below $5.32$. Its exact value, the equality $V(4)=V_\infty$ and the possibility of a jump in $V(M)$ remain open.

## Which bodies pass?

[The class threshold](CLASS_THRESHOLD.md) is sharp separately for continuous motion, rectifiable motion, motion with clearance and connected sets of poses. For each positive gap below $\sqrt{33}$, [examples with a prescribed jump](TIP_JUMP.md) concern the largest passing scale of a single shape. This leaves the optimization over all shapes open.

[Realization examples](ASTRA_REALIZATION.md) show why a connected set of legal poses need not yield a path. Whether some body of volume $V_\infty$ admits a continuous passage remains open. For $M=6$ the [pressure argument](PRESSURE_CONE.md) assumes a relaxed maximizer with an ordinary motion and continuation of components over an open patch of directions of width greater than $\sqrt2$. On that patch the nonatomic part of the specified surface-normal measure has nowhere dense support. Existence of such a patch in general and the case of dense facet normals remain unresolved.

## Reproducing the finite checks

Use Python 3 with SymPy installed. From this directory run

```sh
set -e
for script in ./*.py
do
    python3 -B "$script"
done
```

The [diameter script](sofa-depth-check.py) checks 74 scalar comparisons. [Span](sofa-span-check.py) and [sections](sofa-sections-check.py) check algebra and rational bounds. The [two-ball argument](ASTRA_TWO_BALLS.md) has [polynomial](astra_ball_algebra.py), [sign](astra_ball_refinement.py) and [trigonometric](check-ball-estimates.py) checks. The geometric implications and topological arguments require the proofs in the notes.

## Manuscripts by topic

Follow the links in each manuscript for dependencies. The [adjacent cube layers](TWO_CUBES.md) and the [earlier two-cube argument](../attainment/TWO_CUBES.md) are separate manuscripts.

### Volumes, sections and transfer between lengths

* [Глубина сечения и разные хорды в коридоре О’Рурка](sofa-depth.md)
* [Проход в одной из двух полос и зависимость от расстояния](sofa-covered.md)
* [Наименьший просвет стабилизации и его граничное значение](STABILIZATION.md)
* [Поворот всех положений на один угол и нулевой просвет в задаче О’Рурка](ZERO_TRANSFER.md)
* [Два плоских поворота с ограниченной высотой и объёмом больше 1,61226](sofa-arcs.md)
* [Два плоских поворота при сколь угодно коротком промежутке](sofa-short.md)
* [Если каждую точку закрепить за одной полосой на время поворота](sofa-fixed-strips.md)
* [Достижимость для двух плоских поворотов с произвольным продольным вращением](sofa-planar.md)
* [Верхняя оценка 799/300 для выхода из квадратной трубы в слой](sofa-fibres.md)
* [Две обязательные ориентации дают общую оценку для всех просветов](sofa-two-poses.md)
* [Объём коротких продольных сечений на первом диагональном положении](sofa-span.md)
* [Выпуклые оболочки концевых сечений в коридоре О’Рурка](sofa-sections.md)
* [Зазор между двумя частями плоского сечения](sofa-section-gap.md)
* [Явная устойчивость оценки по диаметру при изменении просвета](sofa-separation.md)
* [Объёмная плотность и поверхность широкой опоры](sofa-density.md)
* [Как меняется предельный объём при изменении расстояния между поворотами](sofa-perimeter.md)

### Admissible lengths and jumps for a fixed shape

* [Точный просвет стабилизации классов тел в задаче О’Рурка](CLASS_THRESHOLD.md)
* [Какие просветы допускает маршрут вращений](ORDERED_LIFT.md)
* [Точный порог стабилизации класса тел с центральным шаром](CENTERED_BALL.md)
* [Диваны с заданным интервалом проходимости и скачком допустимого масштаба](SHAPE_JUMP.md)
* [Скачок масштаба при сколь угодно малом положительном просвете](SMALL_JUMP.md)
* [Два поперечных диска и скачки допустимого масштаба до просвета $7/\sqrt2$](DISK_JUMP.md)
* [Все просветы скачков при оптимизации масштаба одной формы](TIP_JUMP.md)

### Necessary conditions for a jump in volume

* [Где может сосредоточиться препятствие к переносу объёма через скачок](SINGULAR_CONTACTS.md)
* [Что необходимо для скачка при единичном просвете и особых точках на прямой](sofa-one.md)
* [Коллинеарные особенности при единичном просвете. Случай диаметра 3](sofa-one-critical.md)
* [Золотое сечение. Жёсткость исключительного диаметра](GOLDEN_GAP.md)
* [Четыре коллинеарные станции при золотом сечении](GOLDEN_CRITICAL.md)
* [Три точки локальной невыпуклости и отсутствие скачка](ONE_LINK.md)
* [Два отрезка с общей вершиной в задаче о скачке объёма](TWO_LINKS.md)
* [Три особые точки и равновесия треугольника](TRIANGLE_STRESS.md)
* [Четыре разделённые области особенностей при скачке](THREE_CLUSTERS.md)
* [Ограниченная сложность тела и алгебраические длины скачков](SEMIALGEBRAIC.md)
* [Полуалгебраические множества на контактах и произвольные присоединения](STRATIFIED_CONTACTS.md)
* [Точное присоединение к поверхности и плоские диски в особых точках](SURFACE_JOINS.md)

### Forces, constraints and contact geometry

* [Как исключить тонкие соединители из равновесия](CONTACT_CHORDS.md)
* [Ящик длины два и несовместимость контактов с общей ветвью](BOX_PARTNERS.md)
* [Алгебраические просветы при конечном числе особых точек](FINITE_STRESS.md)
* [Устойчивость графа контактов при группировке точек и поз](MIXED_STRESS.md)
* [Насколько далеко от конечного равновесия должен быть скачок](LOG_STRESS.md)
* [Бесконечная простая цепь в графе контактов](RAY_STRESS.md)
* [Бесконечная цепь скользящих контактов на внутренних рёбрах](SLIDING_RAY.md)
* [Устойчивость критерия прямой и отрицательная работа в вертикальном пределе](TUBULAR_CONTACTS.md)
* [Силы у концов узкой трубки](TUBULAR_ENDS.md)
* [Обход активных реперов на связном следе](COLLARS.md)
* [Положение глубокой части тела при двойном контакте на опоре](CUT_SIDE.md)
* [Плотность вдоль прямых на группе масштабов и внутреннее ребро на опоре](CUSP_DENSITY.md)
* [Два соседних единичных слоя и противоположные контакты](TWO_CUBES.md)
* [Доля тройных и четверных равновесий и ненулевая нагрузка на ребро](PAIRED_MASS.md)

### Attainment, support directions and pressure

* [Замена пути с локализацией всех посещений вне малой меры](SCAFFOLD.md)
* [Собственный центр каждого предельного посещения](SCAFFOLD_CENTERS.md)
* [Давление на опорных отрезках при открытом отображении углов](FLAT_PRESSURE.md)
* [Направления, с которых нет подхода к опорному отрезку](PRESSURE_CONE.md)
* [Колебание критического угла на диске и смешанная производная](DISK_ANGLES.md)
* [Мера изменения второй строки и знаки на разрывах](ANGLE_VARIATION.md)
* [Изоляция двойного контакта на упорядоченном сечении](ISOLATED_TOUCH.md)

### Realization of pose sets and discrete approximations

* [Источники и границы сравнения](ASTRA_SOURCES.md)
* [Когда связный проход по коридору О’Рурка не даёт движения](ASTRA_REALIZATION.md)
* [Почти линейные оценки на каждом масштабе не дают единого маршрута](ASTRA_BUDGET.md)
* [Сложность прохождения одного тела и выбора расписания](ASTRA_COMPLEXITY.md)
* [Произвольные препятствия в одном повороте при окружности тонких нормалей](ASTRA_CIRCLE.md)
* [Произвольные препятствия при четырёх площадках тонких нормалей](ASTRA_PATCH.md)
* [Одно тело проходит при нулевом просвете и не проходит ни при одном положительном](ASTRA_SWITCH.md)
* [Сколько передач нужно на сетке при спрямляемом пути вращений](ASTRA_SWITCH_BUDGET.md)
* [Поперечные опоры и число передач на исходной сетке](ASTRA_TRANSFER_FACES.md)
* [Три точки у каждого внутреннего угла и число передач](ASTRA_TRANSFER_TRIPLES.md)

### Path selection, angles and lifting

* [Согласование отдельных разрешений и точное число необходимых путей](ASTRA_PLANAR.md)
* [Бесконечное число дополнительных областей и сохранение путей](ASTRA_HOLES.md)
* [От раздельных оценок к одному движению через сечения меток](ASTRA_SECTIONS.md)
* [Прохождение в полном масштабе по компонентам тонких нормалей](ASTRA_NORMALS.md)
* [Открытая проекция и счётные угловые слои у настоящего дивана](ASTRA_COUNTABLE.md)
* [Разделение двух реперов и перенос порядка по петлям нормалей](ASTRA_ORDER.md)
* [За пределом конечных угловых слоёв. Одна нарушенная тройка](ASTRA_GAPS.md)
* [Обход заданного направления через счётное множество компонент](ASTRA_AVOIDANCE.md)
* [Общие дуги для несчётного семейства компонент](ASTRA_ARCS.md)
* [Возврат сечений при одной строгой дуге второй строки](ASTRA_SHEETS.md)
* [Одна и та же материальная точка в бесконечной последовательности запретов](ASTRA_ONE_POINT.md)
* [Счётные угловые слои на диске с открытой проекцией и строгими ширинами](ASTRA_PATCH_COUNTABLE.md)
* [Строгие ширины и невырожденная граница области нормалей](ASTRA_PATCH_INTERIOR.md)

### Inballs, widths and geometry of maximizing bodies

* [Где может находиться шар диаметра один в большом диване О’Рурка](ASTRA_INBALL.md)
* [Два шара диаметра один в позах большого дивана](ASTRA_TWO_BALLS.md)
* [Три пары контактов и устойчивость центра почти полного шара](ASTRA_CENTERS.md)
* [Широкие опорные направления на каждом следе максимизатора](ASTRA_WIDE.md)
* [Три различные компоненты при одной обязательной внешней строке](ASTRA_WIDE_FIBERS.md)
* [Конечное исключение дисков направлений и обе главные кривизны](ASTRA_CUTOUTS.md)
* [Смешанная производная опоры и несчётно много компонент реперов](ASTRA_MIXED.md)
* [Достаточно концов углового отрезка](ASTRA_MIXED_ENDS.md)
* [Максимумы нарушения и три параболические оценки в повороте](ASTRA_PEAKS.md)
* [Горизонтальные повороты и точное условие на вторые разности](ASTRA_CURVATURE.md)
* [Совпадение строк у графика и запрета. Граница одной трети](ASTRA_MATCH.md)
* [Исключение расположения опор за обоими плечами](ASTRA_CHARACTERISTICS.md)

### Forced contacts, chord signs and transverse estimates

* [Упорядоченные разрезы и обязательные значения одного пути](ASTRA_BARRIERS.md)
* [Двойное равенство на вынужденном переходе](ASTRA_CROSSINGS.md)
* [Единичная хорда второй строки на точной глубине](ASTRA_EXACT_CHORD.md)
* [Исключение двух перпендикулярных единичных хорд на открытой части переходов](ASTRA_ZERO_CHORD.md)
* [Границы двух частей семейства при отрицательном коэффициенте](ASTRA_INTERFACES.md)
* [Поперечная вторая производная в случае отрицательного коэффициента](ASTRA_NEGATIVE.md)
* [Строгие дуги по обе стороны критического центра](ASTRA_RAYS.md)
* [Продолжение обеих дуг до края диска и один общий кусок материала](ASTRA_FULL_RAYS.md)
* [Положительный коэффициент в обязательной точной хорде](ASTRA_POSITIVE.md)
* [Длинные хорды вблизи опорной плоскости и верхний конец коэффициента](ASTRA_LONG_SEGMENTS.md)
* [Нижняя граница поперечной второй производной и внутренность по ширине](ASTRA_TRANSVERSE.md)
* [Обе опоры единичной хорды и знак разности их площадей](ASTRA_BOTH_ENDS.md)
* [Посещения второй строки на произвольном движении и стационарные партнёры](ASTRA_VISITS.md)
* [Простые корни и нагрузка вне единичной хорды](ASTRA_SIMPLE_ROOTS.md)
