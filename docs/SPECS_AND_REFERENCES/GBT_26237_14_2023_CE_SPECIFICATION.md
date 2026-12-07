# GB/T 26237.14—2023: Справочное описание части стандарта по капиллярному электрофорезу и STR-типированию

> **Источник:** Национальный стандарт КНР **GB/T 26237.14—2023** (*«Информационные технологии — Форматы обмена биометрическими данными — Часть 14: Данные ДНК»* / 信息技术 生物特征识别数据交换格式 第14部分：DNA数据), модифицированная адаптация международного стандарта **ISO/IEC 19794-14:2013 (MOD)**, согласованная с **GB/T 26237.1—2022** (XML-рамка кодирования, аналог ISO/IEC 19794-1).
>
> **Область охвата документа:** данный файл фиксирует только те разделы, таблицы и элементы XML-схемы (Приложение A) стандарта GB/T 26237.14—2023, которые относятся к **капиллярному электрофорезу (CE)**, **STR-типированию** (аутосомные STR, Y-STR, X-STR, половые маркеры) и обмену **электрофореграммами (EPG)**. Разделы по мтДНК-секвенированию, SNP, гаплотипам, геномному секвенированию (NGS/MPS) и биометрическим контейнерам, не относящимся к CE, упомянуты лишь там, где они входят в общие контейнеры XSD.

---

## 1. Архитектура стандарта, пространства имён и лицензионный статус XSD

### 1.1. Общая характеристика формата

- **Формат обмена:** XML 1.0, кодировка `UTF-8`, строгая схема W3C XML Schema (нормативное Приложение A, стр. 30–49 стандарта).
- **Принципиальное отличие от лёгких профильных форматов (CODIS CMF 3.2, DDEM v0.9):** GB/T 26237.14—2023 покрывает не только итоговые вызовы аллелей (STR-профиль), но и **сырые данные капиллярного электрофореза**:
  - временные ряды флуоресценции по каналам красителей;
  - таблицу калибровки «время прогона ↔ длина фрагмента в парах оснований» по внутреннему стандарту размеров (ILS / 分子量内标);
  - описание панели маркеров (`panel`, включая диапазоны длин, красители и коэффициент шума);
  - описание бинов аллелей (`bin`);
  - референсную электрофореграмму (аллельный ладдер / референсный прогон);
  - богатые метаданные образца, лаборатории, аккредитации, прибора, технологии типирования и родословных связей.

### 1.2. Пространства имён и шапка XSD-схемы (Приложение A, стр. 30)

```xml
<xs:schema
    xmlns:xs="http://www.w3.org/2001/XMLSchema"
    xmlns="http://standards.iso.org/iso-iec/19794/-14/ed-1"
    xmlns:dna="http://standards.iso.org/iso-iec/19794/-14/ed-1"
    xmlns:cmn="http://standards.iso.org/iso-iec/19794/-1/ed-2/amd/2"
    targetNamespace="http://standards.iso.org/iso-iec/19794/-14/ed-1"
    elementFormDefault="qualified"
    attributeFormDefault="unqualified">
```

- **Целевое пространство имён (`targetNamespace`):** `http://standards.iso.org/iso-iec/19794/-14/ed-1`
- **Импортируемая базовая схема (`cmn`):**
  - `namespace="http://standards.iso.org/iso-iec/19794/-1/ed-2/amd/2"`
  - `schemaLocation="19794-1_ed2_amd2.xsd"` (общие биометрические типы из GB/T 26237.1—2022 / ISO/IEC 19794-1:2011/Amd 2)
- **Квалификация имён:** элементы квалифицированы (`elementFormDefault="qualified"`), атрибуты не квалифицированы (`attributeFormDefault="unqualified"`).
- **Справочник соответствия китайских и английских терминов:** в теге `<xs:import>` в печатном тексте стандарта указан нестандартный атрибут `Chinese-English-list="https://github.com/BGI-FGI/Chinese-DNA-Format-Standard/blob/master/Chinese-English%20Human%20DNA%20List.md"`.

> **Важно для реализации валидатора:** строгий парсер W3C XSD 1.0 отклонит нестандартный неквалифицированный атрибут `Chinese-English-list` внутри `<xs:import>`. При использовании схемы для программной валидации его следует выносить в `<xs:annotation>` / комментарий, а также обеспечивать локальную копию `19794-1_ed2_amd2.xsd`.

### 1.3. Лицензионный статус XSD-схемы из Приложения A

В заголовке нормативного Приложения A (стр. 30) прямо содержится разрешительная лицензионная оговорка (аналог MIT-разрешения из ISO/IEC 19794-14):
- любому лицу, получившему копию схемы, **бессрочно и безвозмездно** предоставляется право использовать, копировать, изменять, объединять и распространять копию схемы для разработки, реализации, установки и использования программного обеспечения;
- схема предоставляется «как есть», без гарантий;
- при **модификации** схемы требуется включить уведомление о том, что схема модифицирована из схемы ISO/IEC 19794-14 и не должна трактоваться как соответствующая указанному стандарту.

Это делает схему GB/T 26237.14—2023 юридически пригодной для реализации и распространения в составе открытого ПО (в том числе под лицензией GNU AGPLv3, как FragalyseQt).

---

## 2. Модель данных STR-типирования (аутосомные STR, Y-STR, X-STR)

В GB/T 26237.14—2023 результаты капиллярного STR-типирования разделены по типу маркеров внутри блока `DnaTypingDataType`, но для всех типов STR (аутосомных, Y-STR и X-STR) используется **единая иерархия типов `StrLocusType`** (Приложение A, стр. 30–31).

### 2.1. Иерархия XML-типов STR

```text
StrLocusType
└── StrLocusInformation [0..*] (StrLocusInfoType)
      ├── StrLocusHeader [1] (StrLocusHeaderType)
      │     ├── NameOfStrLocusMarker (xs:string)     ← имя локуса (например, D8S1179, DYS391, DXS10103)
      │     └── StrStatus (StrLocusStatusType)       ← статус типирования локуса
      └── StrAlleleCall [1..*] (StrAlleleCallType)
            ├── StrOperator (StrOperatorType)        ← оператор значения аллеля
            ├── StrAlleleCallNumber1 (xs:float)      ← основное числовое значение аллеля (напр. 9.3, 14)
            └── StrAlleleCallNumber2 [0..1] (xs:float) ← верхняя граница (только для StrOperator="Range")
```

### 2.2. Перечисления (Enums) для STR

#### `StrLocusStatusType` — статус локуса

| Значение XSD | Значение в тексте стандарта (кит.) | Смысл |
| :--- | :--- | :--- |
| `Normal` | 正常状态 | Нормальный результат типирования (аллели определены) |
| `SilentAllele` | 沉默等位基因 | Нулевой / «молчащий» аллель (выпадение аллеля, мутация сайта связывания праймера) |
| `NotDetermined` | 不能正确判定 | Результат не удалось достоверно определить (артефакты, деградация, вне бинов / OL) |
| `NotAnalysed` | 没有分析 | Локус не анализировался |

#### `StrOperatorType` — оператор аллельного вызова

| Значение XSD | Смысл | Использование `StrAlleleCallNumber1` / `Number2` |
| :--- | :--- | :--- |
| `Equal` | Точное число повторов (`= N`) | Заполняется `StrAlleleCallNumber1` (напр. `14` или микроаллель `9.3`); `Number2` опускается |
| `LowerLimit` | Меньше указанного порога (`< N`, напр. `<8`) | Граница в `StrAlleleCallNumber1` |
| `UpperLimit` | Больше указанного порога (`> N`, напр. `>30`) | Граница в `StrAlleleCallNumber1` |
| `Range` | Диапазон значений (`[N1, N2]`) | Нижняя граница в `StrAlleleCallNumber1`, верхняя — в `StrAlleleCallNumber2` |

### 2.3. Важные особенности STR-модели для CE-анализа

1. **Числовой тип `xs:float` для аллелей:** микроаллели вроде `9.3` или `18.2` хранятся нативно как `xs:float`. При этом **нечисловые** обозначения (например, `X`/`Y` для `Amelogenin`, `OL`, `INC`) в `StrAlleleCallNumber1` не помещаются:
   - определение пола (`Amelogenin` / Y-маркеры) вынесено в отдельное поле пола/метаданные образца или кодируется отдельно от `xs:float` STR-аллелей (в Приложении A также присутствует отдельный половой статус в заголовке/данных типирования);
   - нетипируемые/внеладдерные вызовы (`OL`) отражаются через `StrStatus="NotDetermined"` (а не строкой `"OL"`).
2. **Неограниченное число аллелей на локус (`maxOccurs="unbounded"`):** в отличие от DDEM v0.9 (жёсткий предел `maxOccurs="8"`), схема естественным образом поддерживает триаллельные локусы, дупликации Y-STR (например, `DYS385a/b`, `DYS389I/II`, `DYF387S1`) и сложные смеси ДНК.
3. **Гомозиготы vs выпадение аллеля:** наличие `StrStatus="SilentAllele"` позволяет явно отличать истинную гомозиготу от подозреваемого «молчащего» аллеля — чего нет ни в CODIS CMF 3.2, ни в DDEM v0.9.
4. **Открытое имя локуса (`xs:string`):** `NameOfStrLocusMarker` не зажат в жёсткий XSD-enum, а опирается на нормативные/справочные перечни маркеров (Приложение D) — это позволяет без ломки схемы поддерживать новые мультиплексные CE-наборы (21+, 24, 27, 30+ локусов, Y-STR, X-STR).

---

## 3. Представление данных капиллярного электрофореза (Электрофореграммы — Раздел 6.4.3.2.10, табл. 37–51, Приложение A стр. 34–38)

Это **ключевая часть стандарта для FragalyseQt**, полностью отсутствующая в DDEM v0.9 и CODIS CMF 3.2. Стандарт формализует весь цикл данных капиллярного электрофореза: сырые кривые флуоресценции, калибровку по внутреннему стандарту размеров (ILS), панель маркеров и таблицу бинов аллелей.

### 3.1. Общая структура `ElectropherogramType` (табл. 37, стр. 21 & стр. 38)

```text
ElectropherogramType
├── SampleData (EpgType)         ← исходная электрофореграмма образца (табл. 38)
│     ├── TfsdData (TfsdType)    ← сырые кривые: время скана × интенсивность по красителям (табл. 39–41)
│     ├── TbpcData (TbpcType)    ← калибровка ILS: время скана ↔ длина фрагмента в п.н. (табл. 42–43)
│     ├── PanelData (PanelType)  ← панель маркеров: локус, краситель, [min, max] п.н., шум (табл. 44–45)
│     └── BinData (BinType)      ← бины аллелей: аллель, ср. размер п.н., ±допуск п.н. (табл. 46–48)
├── ReferenceData (EpgRefType)   ← референсная электрофореграмма / аллельный ладдер (табл. 49)
│     └── TfsdData (TfsdType)    ← сырые кривые референсного прогона
└── MitoEpgData (EpgMitoType)    ← электрофореграмма мтДНК-секвенирования (табл. 50–51, не для STR-CE)
      ├── TfsdData (TfsdType)
      └── DyeBaseAssignment [0..*] (DyeBaseAssignType: DyeName + BaseType[IUPAC])
```

> **Замечание по XSD `ElectropherogramType` (стр. 38):** в печатной схеме элементы `SampleData`, `ReferenceData` и `MitoEpgData` объявлены внутри `<xs:sequence>` без `minOccurs="0"` (то есть формально все три обязательны). Для STR капиллярного электрофореза `MitoEpgData` смысловой нагрузки не несёт — при генерации строго валидного по XSD файла либо оставляют пустую обёртку, либо при локальной адаптации схемы (разрешённой лицензией Приложения A) переводят `ReferenceData` и `MitoEpgData` в `minOccurs="0"`.

### 3.2. Сырые кривые флуоресценции — `TfsdType` (табл. 39–41, стр. 21–22 & стр. 35)

`Tfsd` = **Time and Fluorescence Strength Data** (`时间和荧光强度`).

| XML-элемент | Тип XSD | Кратность | Таблица стандарта | Назначение |
| :--- | :--- | :---: | :--- | :--- |
| `RunName` | `xs:string` | `1` | Табл. 39 (8 Byte*) | Пользовательское имя прогона / запуска прибора |
| `SampleFileName` | `xs:string` | `1` | Табл. 39 (8 Byte*) | Имя файла образца (например, `PPF6C_2800M.hid`, `sample.fsa`) |
| `ElectropherogramDyeDataSet` | complex | `0..1` | Табл. 39–40 | Контейнер перечня флуоресцентных красителей |
| `  └─ ElectropherogramDyeData` | `ElectropherogramDyeDataType` | `0..*` | Табл. 40 | Запись списка красителей |
| `       └─ DyeName` | `xs:string` | `0..*` | Табл. 40 | Названия каналов/красителей (4-, 5-, 6-цветные системы, напр. `6-FAM`, `VIC`, `NED`, `PET`, `LIZ`) |
| `ElectropherogramTimeDataSet` | complex | `0..1` | Табл. 39, 41 | Контейнер временных отсчётов электрофореграммы |
| `  └─ ElectropherogramTimeData` | `ElectropherogramTimeDataType` | `0..*` | Табл. 41 | Один временной отсчёт (точка сканирования) |
| `       ├─ TimeIntheRun` | `xs:integer` | `1` | Табл. 41 | Время прогона / индекс отсчёта (внимание на регистр: строчная `t` в `Inthe`) |
| `       └─ FluorescenceStrengths` | complex | `0..1` | Табл. 41 | Контейнер интенсивностей по каналам в данной точке |
| `            └─ FluorescenceStrength` | `xs:float` | `0..*` | Табл. 41 | Значение флуоресценции (RFU) для красителя 1..*n* |

*\*Примечание: столбец «长度 (Byte)» в текстовых таблицах раздела 6 унаследован от бинарной/табличной нотации ISO/IEC 19794-14 и не ограничивает длину `xs:string` в нормативной XSD-схеме Приложения A.*

### 3.3. Калибровка времени и длины фрагмента (ILS) — `TbpcType` (табл. 42–43, стр. 22–23 & стр. 36)

`Tbpc` = **Time–Base Pair Correspondence Data** (`时间与碱基对关联数据`). В тексте стандарта (стр. 22) прямо разъясняется физический смысл: поскольку капиллярный электрофорез непосредственно регистрирует только время выхода и амплитуду пика, перевод времени в длину фрагмента (в парах оснований, bp) вычисляется по **внутреннему стандарту размеров (ILS / 分子量内标)**, который трактуется как встроенный референсный образец.

| XML-элемент | Тип XSD | Кратность | Таблица стандарта | Назначение |
| :--- | :--- | :---: | :--- | :--- |
| `RunName` | `xs:string` | `1` | Табл. 42 | Имя прогона |
| `SampleFileName` | `xs:string` | `1` | Табл. 42 | Имя файла образца |
| `CorrespondenceDataSet` | complex | `0..1` | Табл. 42 | Набор опорных калибровочных точек |
| `  └─ CorrespondenceData` | `CorrespondenceDataType` | `0..*` | Табл. 43 | Одна калибровочная пара |
| `       ├─ TimeInTheRun` | `xs:integer` | `1` | Табл. 43 | Время/индекс скана (здесь заглавная `T` в `InThe`!) |
| `       └─ BasePairSize` | `xs:float` | `0..1` | Табл. 43 (≥ 0) | Соответствующая длина фрагмента в п.н. (bp) |

### 3.4. Описание панели маркеров — `PanelType` (табл. 44–45, стр. 23 & стр. 36)

| XML-элемент | Тип XSD | Кратность | Таблица стандарта | Назначение |
| :--- | :--- | :---: | :--- | :--- |
| `PrimerSetName` | `xs:string` | `1` | Табл. 44 | Название набора праймеров / панели (напр. `PowerPlex Fusion 6C`) |
| `PanelAlleleDataSet` | complex | `0..1` | Табл. 44 | Контейнер описаний локусов панели |
| `  └─ PanelAlleleData` | `PanelAlleleDataType` | `0..*` | Табл. 45 | Параметры одного локуса в панели |
| `       ├─ LocusName` | `xs:string` | `1` | Табл. 45 | Имя локуса (напр. `D8S1179`) |
| `       ├─ DyeName` | `xs:string` | `0..1` | Табл. 45 | Краситель/канал локуса |
| `       ├─ MinAlleleSize` | `xs:float` | `0..1` | Табл. 45 (≥ 0) | Нижняя граница диапазона длин локуса (п.н.) |
| `       ├─ MaxAlleleSize` | `xs:float` | `0..1` | Табл. 45 (≥ 0) | Верхняя граница диапазона длин локуса (п.н.) |
| `       └─ NoiseRatio` | `xs:float` | `0..1` | Табл. 45 (`0.0–1.0`) | Пороговый коэффициент шума (отношение к сигналу для валидного чтения пика) |

### 3.5. Описание бинов аллелей — `BinType` (табл. 46–48, стр. 23–24 & стр. 37)

| XML-элемент | Тип XSD | Кратность | Таблица стандарта | Назначение |
| :--- | :--- | :---: | :--- | :--- |
| `PrimerSetName` | `xs:string` | `1` | Табл. 46 | Название набора праймеров / панели |
| `BinLocusDataSet` | complex | `0..1` | Табл. 46 | Контейнер локусов с бинами |
| `  └─ BinLocusData` | `BinLocusDataType` | `0..*` | Табл. 47 | Бины одного локуса |
| `       ├─ LocusName` | `xs:string` | `1` | Табл. 47 | Имя локуса (напр. `D8S1179`) |
| `       └─ BinCallDataSet` | complex | `0..1` | Табл. 47 | Набор бинов аллелей данного локуса |
| `            └─ BinCallData` | `BinCallDataType` | `0..*` | Табл. 48 | Один бин аллеля |
| `                 ├─ StrAlleleCall` | `StrAlleleCallType` | `1` | Табл. 48 | Вызов аллеля (`StrOperator` + `StrAlleleCallNumber1`) |
| `                 ├─ AverageBasePairSize` | `xs:float` | `1` | Табл. 48 | Средний (номинальный) размер аллеля в п.н. |
| `                 ├─ MinusDeviationBasePairSize` | `xs:float` | `1` | Табл. 48 | Максимальное отрицательное отклонение в п.н. (левая полуширина окна) |
| `                 └─ PlusDeviationBasePairSize` | `xs:float` | `1` | Табл. 48 | Максимальное положительное отклонение в п.н. (правая полуширина окна) |

### 3.6. Прямое отображение на внутреннюю модель FragalyseQt

Структура `EpgType` почти один-в-один ложится на сущности, уже существующие в FragalyseQt:

| Сущность GB/T 26237.14—2023 | Соответствие в FragalyseQt |
| :--- | :--- |
| `TfsdData` (`DyeName`, `TimeIntheRun`, `FluorescenceStrength`) | `s.Dye`, каналы сигнала `s.ch[0..n-1]` из ABIF/FSA/HID/FRF |
| `TbpcData` (`TimeInTheRun` ↔ `BasePairSize`) | Пары опорных пиков ILS (`ladder_peaks` ↔ `size_std`) и/или калиброванная ось `s.x_plot` |
| `PanelData` (`LocusName`, `DyeName`, `MinAlleleSize`, `MaxAlleleSize`) | Словарь маркеров из `panelparser.py` (`marker['dye']`, `marker['min_size']`, `marker['max_size']`) |
| `BinData` (`StrAlleleCall`, `AverageBasePairSize`, `MinusDeviationBasePairSize`, `PlusDeviationBasePairSize`) | Записи `marker['alleles']` из `panelparser.py` (`label`, `size`, `left_bin`, `right_bin`) |
| `StrLocusType` (`NameOfStrLocusMarker`, `StrStatus`, `StrAlleleCall`) | Результаты аллельного вызова `assign_alleles()` / `AlleleCall` |

---

## 4. Полная обёртка XML-документа `<Dna>` и метаданные

В отличие от DDEM v0.9, где файл содержит минимальный заголовок и список образцов, стандарт GB/T 26237.14—2023 упаковывает данные STR и электрофореграмм в полную биометрическую структуру `<Dna>` (Приложение A, стр. 42–49).

### 4.1. Верхний уровень документа

```text
<Dna cmn:SchemaVersion="..." xmlns="http://standards.iso.org/iso-iec/19794/-14/ed-1"
     xmlns:cmn="http://standards.iso.org/iso-iec/19794/-1/ed-2/amd/2">
├── GeneralHeader [1] (GeneralHeaderType)
│     ├── FormatIdentifier              ← "Dna" (maxLength=3)
│     ├── Version (cmn:VersionType)     ← версия формата
│     ├── CommunicationDirection        ← "Request" | "Answer"
│     ├── SendingParty (PartyType)      ← NationalityCode, EntityName, PersonName
│     ├── ReceivingParty (PartyType)    ← NationalityCode, EntityName, PersonName
│     ├── EntityType                    ← G, GM, GR, I, IM, IR, O, OM, OR, U, UM, UR
│     └── DateAndTimeOfDataProcessing   ← xs:dateTime (ISO-8601)
└── Representations [0..1]
      └── Representation [1..*] (DnaRepresentationType)
            ├── RepresentationHeader [1] (RepresentationHeaderType)
            ├── DnaTypingData [1] (DnaTypingDataType)
            └── DnaTyping [1] (DnaTypingType)
```

### 4.2. Заголовок представления образца (`RepresentationHeaderType`, стр. 44–47)

| Элемент | Тип | Кратность | Описание / допустимые значения |
| :--- | :--- | :---: | :--- |
| `SampleCollectionDate` | `xs:dateTime` | `1` | Дата и время отбора образца |
| `SampleCategory` | `SampleCategoryType` | `1` | Категория образца (30 значений enum, см. ниже) |
| `SampleCellularType` | `SampleCellularType` | `1` | Тип биоматериала (14 значений enum, см. ниже) |
| `SampleTypingTechnology` | `SampleTypingTechnologyType` | `1` | Технология типирования (`Str`, `YStr`, `MtDna`, `Snp`, `Haplotype`, `Electropherogram`, `NgsData`, `UserDefinedTyping`) |
| `SpecimenContributor` | `SpecimenContributorType` | `1` | Известность донора: `Known` \| `Unknown` (`maxLength=7`) |
| `SampleCollectionMethod` | `xs:string` | `0..1` | Метод отбора образца |
| `SampleCollectionLocation` | `xs:string` | `0..1` | Место отбора (текстовое описание) |
| `SampleCollectionGeoLocation` | `GeoLocationType` | `0..1` | Геокоординаты (`Latitude`, `Longitude` — `xs:float`, система CGCS2000) |
| `PedigreeTrees` | complex | `0..1` | Родословные деревья (`PedigreeTree` → `Pedigree` → `PedigreeId`, `PedigreeMembers` → `PedigreeMember`: `PedigreeMemberId`, `SpecimenId` (≤24 симв.), `MotherId`, `FatherId`, `PedigreeMemberStatus` (`Known`\|`Unknown`), `Gender` (`Male`\|`Female`)) |

#### Перечисления `RepresentationHeaderType`

- **`SampleCategoryType` (30 значений):**
  - Задержанные/осуждённые/подозреваемые: `Arrestee`, `ConvictedOffender`, `Detainee`, `KnownSuspect`, `KnownSuspectedTerrorist`, `Insurgent`
  - Следы/неопознанные/потерпевшие: `UnknownForensic`, `MissingPerson`, `UnidentifiedLiving`, `UnidentifiedDead`, `KnownVictim`
  - Родственники: `MaternalRelative`, `PaternalRelative`
  - Заявленное родство (*Claimed*): `ClaimedBiologicalChild`, `ClaimedBiologicalFather`, `ClaimedBiologicalMother`, `ClaimedBiologicalSibling`, `ClaimedBiologicalSpouse`
  - Подтверждённое родство (*Actual*): `ActualBiologicalChild`, `ActualBiologicalFather`, `ActualBiologicalMother`, `ActualBiologicalSibling`, `ActualBiologicalSpouse`
  - Усыновлённое/приёмное родство (*Adoptive*): `AdoptiveBiologicalChild`, `AdoptiveBiologicalFather`, `AdoptiveBiologicalMother`, `AdoptiveBiologicalSibling`, `AdoptiveBiologicalSpouse`
  - Прочее: `Other`, `Unspecified`

- **`SampleCellularType` (14 значений):**
  `Blood`, `Bone`, `BuccalCell`, `CommingledBiologicalMaterial`, `Hair`, `Saliva`, `Semen`, `Skin`, `SweatFingerprint`, `Tissue`, `ToothPulp`, `Other`, `Unknown`, `Unspecified`.

- **`SampleTypingTechnologyType` (8 значений):**
  `Str`, `YStr`, `MtDna`, `Snp`, `Haplotype`, `Electropherogram`, `NgsData`, `UserDefinedTyping`.
  > **Примечание для CE:** для экспорта профилей и сырых электрофореграмм капиллярного электрофореза используются значения `Str`, `YStr` и `Electropherogram`. Отдельного перечисления `XStr` в `SampleTypingTechnologyType` нет (при этом в `SoaType` оно присутствует как `X-Str`).

### 4.3. Метаданные анализа и аккредитации (`DnaTypingDataType`, стр. 42–43)

| Элемент | Тип | Кратность | Описание |
| :--- | :--- | :---: | :--- |
| `DateAndTimeOfAnalaysis` | `xs:dateTime` | `1` | Дата и время анализа *(внимание на оригинальное написание `Analaysis` в XSD!)* |
| `BatchId` | `xs:string` | `0..1` | Идентификатор партии / плашки прогона |
| `DnaProfileId` | `xs:string` | `1` | Уникальный идентификатор ДНК-профиля |
| `KitId` | `xs:string` | `0..1` | Идентификатор/название ПЦР-набора (например, `GlobalFiler`, `PowerPlex 21`, `GoldenEye 20A`) |
| `LabCertifications` | complex | `0..1` | Список `LabCertification` (`LabCertificationType`): `NoValidation`, `Cnas`, `Cma`, `Unknown`, `Unspecified` |
| `ScopeOfAccreditations` | complex | `0..1` | Список `ScopeOfAccreditation` (`SoaType`): `BloodType`, `HumanHemoglobin`, `HuamnSemen` *(опечатка в XSD)*, `AutosomalStrAndGender`, `Y-Str`, `X-Str`, `MtDna`, `Other`, `Unspecified` |
| `Request` | `RequestType` | `1` | Тип запроса (`RequestValue` + опц. `UserDefined`) |
| `Result` | `ResultType` | `1` | Статус результата (`ResultValue`: `UnableToProcess`, `NoHit`, `HitUserDefined`, `UserDefined`; опц. `HitUserDefined`, `UserDefined`) |
| `ErrorMessage` | `xs:string` | `0..1` | Текст сообщения об ошибке |
| `SupplementaryMessage` | `xs:string` | `0..1` | Дополнительные комментарии / служебные сведения |

> **Особенность китайской локализации стандарта (MOD к ISO/IEC 19794-14:2013):**
> В `LabCertificationType` вместо международных систем аккредитации закреплены национальные органы КНР — **`Cnas`** (China National Accreditation Service for Conformity Assessment) и **`Cma`** (China Inspection Body and Laboratory Mandatory Approval). В `SoaType` выделены `AutosomalStrAndGender`, `Y-Str`, `X-Str`.

---

## 5. Контейнер типирования `DnaTypingType` и типы запросов (`RequestValue`)

Элемент `DnaTyping` типа `DnaTypingType` (Приложение A, стр. 41) объединяет все ветви данных ДНК стандарта. Все 8 дочерних элементов опциональны (`minOccurs="0"`), однако порядок их следования фиксирован (`xs:sequence`):

| № | Элемент | Тип XSD | Относится к КЭ? | Назначение |
| :-: | :--- | :--- | :-: | :--- |
| 1 | `StrDnaType` | `StrLocusType` | **Да** | Аутосомные STR-локусы (и X-STR, т.к. отдельной ветви для X-STR в XSD нет) |
| 2 | `YstrDnaType` | `StrLocusType` | **Да** | Y-хромосомные STR-локусы (структура идентична `StrDnaType`) |
| 3 | `MtDnaData` | `MtDnaType` | Нет | Митохондриальная ДНК (D-петля, полиморфизмы) |
| 4 | `SnpDnaType` | `SnpLocusType` | Нет | Однонуклеотидные полиморфизмы (SNP) |
| 5 | `HaplotypeDnaData` | `HaplotypeDnaType` | Нет | Данные гаплотипов |
| 6 | `Electropherogram` | `ElectropherogramType` | **Да** | Сырые и обработанные данные капиллярного электрофореза (кривые флуоресценции, красители, калибровка, панели, бины, аллельные лестницы) |
| 7 | `NgsDnaDate` *(sic)* | `NgsType` | Нет | Данные высокопроизводительного секвенирования (NGS / MPS) |
| 8 | `UserDefinedDnaData` | `UserDefinedType` | Опц. | Пользовательское расширение (`DataName`, `DataType`, `DataValue`) |

Для задач капиллярного электрофореза в одной записи `<Representation>` допустимо сочетать, например, `StrDnaType` (или `YstrDnaType`) вместе с `Electropherogram` — передавая одновременно готовые генотипы и исходные электрофореграммы для независимой верификации.

### Допустимые значения `RequestValue` (стр. 41–42)

- `DataSubmission` — загрузка / регистрация профиля в базу данных;
- `DataSubmissionAndSearch` — загрузка профиля с одновременным поиском совпадений;
- `Search` — только поиск без сохранения;
- `UserDefined` — пользовательский тип запроса (расшифровывается в элементе `UserDefined`).

---

## 6. Нормативные справочники локусов капиллярного электрофореза (Приложение D, раздел D.1)

Нормативное Приложение D делит перечни ДНК-локусов на два поколения технологий: **D.1 — первое поколение (капиллярный электрофорез, 毛细管电泳技术)** и D.2 — высокопроизводительное секвенирование (NGS). Ниже приведены полные перечни раздела D.1 (стр. 87–88). Звёздочкой `*` в стандарте отмечены **приоритетно рекомендуемые к использованию локусы** (推荐优先使用位点).

### 6.1. Аутосомные STR-локусы (Таблица D.1, 28 локусов)

| № | Хромосома | Локус | Приоритетный (`*`) | № | Хромосома | Локус | Приоритетный (`*`) |
| :-: | :--- | :--- | :-: | :-: | :--- | :--- | :-: |
| 1 | chr1 | `D1S1656` | | 15 | chr11 | `D11S2368` | `*` |
| 2 | chr2 | `D2S1338` | `*` | 16 | chr11 | `TH01` | |
| 3 | chr2 | `D2S441` | `*` | 17 | chr12 | `D12S391` | `*` |
| 4 | chr2 | `TPOX` | | 18 | chr12 | `vWA` | |
| 5 | chr3 | `D3S1358` | `*` | 19 | chr13 | `D13S317` | `*` |
| 6 | chr4 | `FGA` | | 20 | chr13 | `D13S325` | `*` |
| 7 | chr5 | `D5S818` | `*` | 21 | chr16 | `D16S539` | `*` |
| 8 | chr5 | `CSF1PO` | | 22 | chr16 | `Penta E` | `*` |
| 9 | chr6 | `D6S0143` *(sic)* | | 23 | chr18 | `D18S51` | |
| 10 | chr6 | `SE33` | | 24 | chr18 | `D18S1364` | `*` |
| 11 | chr6 | `D6S1043` | `*` | 25 | chr19 | `D19S433` | `*` |
| 12 | chr7 | `D7S820` | `*` | 26 | chr21 | `D21S11` | `*` |
| 13 | chr8 | `D8S1179` | | 27 | chr21 | `Penta D` | `*` |
| 14 | chr10 | `D10S1248` | | 28 | chr22 | `D22S1045` | `*` |

> **Примечание к строке 9:** в печатном тексте таблицы D.1 напечатано `D6S0143` наряду с `D6S1043 *` (строка 11). При сопоставлении панелей в ПО следует учитывать стандартное написание `D6S1043` и сохранять совместимость с `D6S0143` при импорте, если оно встретится в сторонних выгрузках.
> **Маркер пола `Amelogenin`:** в таблице D.1 отдельно не выделен, но присутствует в таблицах D.2 (№ 60, `*`) и D.3 (№ 35, `*`), а для аутосомных наборов область аккредитации именуется `AutosomalStrAndGender`.

### 6.2. Y-STR локусы (Таблица D.2, 60 позиций)

Приоритетные локусы отмечены `*` (21 позиция):

- **Приоритетные (`*`):** `DYS19(=DYS394)`, `DYS385a`, `DYS385b`, `DYS389I`, `DYS389II`, `DYS390`, `DYS391`, `DYS392`, `DYS393`, `DYS437`, `DYS438`, `DYS439`, `DYS448`, `DYS456`, `DYS458`, `DYS481`, `DYS533`, `DYS576`, `DYS635(Y-GATA-C4)`, `Y-GATA-H4`, `Amelogenin`.
- **Дополнительные:** `DYS388`, `DYS443`, `DYS444`, `DYS446`, `DYS447`, `DYS449`, `DYS459a`, `DYS459b`, `DYS460`, `DYS508`, `DYS510`, `DYS518`, `DYS520`, `DYS522`, `DYS527a(=DYF401a)`, `DYS527b(=DYF401b)`, `DYS531`, `DYS549`, `DYS552`, `DYS557`, `DYS413b`, `DYS570`, `DYS587`, `DYS593`, `DYS596`, `DYS617`, `DYS622`, `DYS626`, `DYS627`, `DYS630`, `DYS643`, `DYS645`, `DYS713`, `DYF387S1a`, `DYF387S1b`, `DYF404S1a`, `DYF406S1b`, `Y-GATA-A10`, `Y-indel`.

### 6.3. X-STR локусы (Таблица D.3, 35 позиций)

- **Приоритетные (`*`, 18 позиций):** `DXS6795`, `DXS6807`, `DXS6810`, `DXS7132`, `DXS7423`, `DXS8378`, `DXS9902`, `DXS10079`, `DXS10101`, `DXS10103`, `DXS10135`, `DXS10148`, `DXS10159`, `HPRTB`, `GATA165B12`, `GATA172D05`, `GATA31E08`, `Amelogenin`.
- **Дополнительные (17 позиций):** `DXS101`, `DXS981`, `DXS6789`, `DXS6800`, `DXS6803`, `DXS6809`, `DXS7133`, `DXS7424`, `DXS8377`, `DXS9898`, `DXS9907`, `DXS10074`, `DXS10075`, `DXS10134`, `DXS10146`, `DXS10162`, `DXS10164`.

---

## 7. Известные опечатки и синтаксические дефекты печатной XSD (Приложение A)

В печатном тексте XSD-схемы в Приложении A (стр. 30–49) присутствует ряд типографских ошибок. При написании валидатора, парсера или экспортёра в FragalyseQt необходимо учитывать их явно:

1. **Ошибочно самозакрытые контейнерные теги (`/>` перед `<xs:complexType>`):**
   В печатной XSD множество родительских `<xs:element ... minOccurs="0"/>` ошибочно закрыты `/>`, хотя сразу за ними идёт вложенный `<xs:complexType>...</xs:complexType></xs:element>`. Это встречается в `LabCertifications`, `ScopeOfAccreditations`, `PedigreeMembers`, `PedigreeTrees`, `Representations`, `AlleleSetData`, `NgsPanelSetData`, а также в части вложенных контейнеров EPG (`EpgType` / `PanelType` / `BinType`). Для валидации W3C XML Schema 1.0 лишний `/` должен быть удалён.
2. **Опечатки в именах XML-элементов и перечислений (важно для совместимости со сторонним ПО):**
   - `DateAndTimeOfAnalaysis` вместо `DateAndTimeOfAnalysis` (`DnaTypingDataType`, стр. 43);
   - `HuamnSemen` вместо `HumanSemen` (`SoaType`, стр. 43);
   - `NgsDnaDate` вместо `NgsDnaData` (`DnaTypingType`, стр. 41);
   - Разнобой регистра в EPG: `TimeIntheRun` в `TfsdType` против `TimeInTheRun` в `TbpcType` (стр. 34–35);
   - В `ElectropherogramType` (стр. 38) элемент `MitoEpgData` напечатан без `minOccurs="0"`, хотя для STR-электрофореграмм данные мтДНК не применимы.
3. **Прочие дефекты схемы вне ветви КЭ:**
   - В `ComparisonSeqDataType` (стр. 41) атрибут `minInclusive="1"` ошибочно указан прямо на `<xs:element name="NgsDepth" type="xs:float" minInclusive="1"/>` вместо `<xs:simpleType><xs:restriction>`.

**Практическая рекомендация для парсера FragalyseQt:** при экспорте придерживаться строгого набора тегов, согласованного с целевым получателем (при необходимости поддерживать опцию совместимости с опечатками стандарта `DateAndTimeOfAnalaysis` / `TimeIntheRun`), а при импорте принимать оба варианта написания регистронезависимо / с алиасами.

---

## 8. Минимальный пример XML для STR-профиля с капиллярной электрофореграммой

```xml
<?xml version="1.0" encoding="UTF-8"?>
<Dna xmlns="http://standards.iso.org/iso-iec/19794/-14/ed-1"
     xmlns:cmn="http://standards.iso.org/iso-iec/19794/-1/ed-2/amd/2"
     cmn:SchemaVersion="1.0">
  <GeneralHeader>
    <FormatIdentifier>Dna</FormatIdentifier>
    <Version>
      <cmn:Major>3</cmn:Major>
      <cmn:Minor>1</cmn:Minor>
    </Version>
    <CommunicationDirection>Request</CommunicationDirection>
    <SendingParty>
      <NationalityCode>CN</NationalityCode>
      <EntityName>ForensicLab_01</EntityName>
      <PersonName>analyst_01</PersonName>
    </SendingParty>
    <ReceivingParty>
      <NationalityCode>CN</NationalityCode>
      <EntityName>NationalDNADB</EntityName>
      <PersonName>intake_service</PersonName>
    </ReceivingParty>
    <EntityType>G</EntityType>
    <DateAndTimeOfDataProcessing>2026-12-07T14:30:00</DateAndTimeOfDataProcessing>
  </GeneralHeader>

  <Representations>
    <Representation>
      <RepresentationHeader>
        <SampleCollectionDate>2026-12-01T10:00:00</SampleCollectionDate>
        <SampleCategory>KnownSuspect</SampleCategory>
        <SampleCellularType>Blood</SampleCellularType>
        <SampleTypingTechnology>Str</SampleTypingTechnology>
        <SpecimenContributor>Known</SpecimenContributor>
      </RepresentationHeader>

      <DnaTypingData>
        <DateAndTimeOfAnalaysis>2026-12-07T14:15:00</DateAndTimeOfAnalaysis>
        <BatchId>RUN_20261207_01</BatchId>
        <DnaProfileId>SAMPLE_2800M</DnaProfileId>
        <KitId>PowerPlex Fusion 6C</KitId>
        <LabCertifications>
          <LabCertification>Cnas</LabCertification>
        </LabCertifications>
        <ScopeOfAccreditations>
          <ScopeOfAccreditation>AutosomalStrAndGender</ScopeOfAccreditation>
        </ScopeOfAccreditations>
        <Request>
          <RequestValue>DataSubmission</RequestValue>
        </Request>
        <Result>
          <ResultValue>HitUserDefined</ResultValue>
        </Result>
      </DnaTypingData>

      <DnaTyping>
        <StrDnaType>
          <StrLocusInformation>
            <StrLocusHeader>
              <NameOfStrLocusMarker>D3S1358</NameOfStrLocusMarker>
              <StrStatus>Normal</StrStatus>
            </StrLocusHeader>
            <StrAlleleCall>
              <StrOperator>Equal</StrOperator>
              <StrAlleleCallNumber1>17</StrAlleleCallNumber1>
            </StrAlleleCall>
            <StrAlleleCall>
              <StrOperator>Equal</StrOperator>
              <StrAlleleCallNumber1>18</StrAlleleCallNumber1>
            </StrAlleleCall>
          </StrLocusInformation>
        </StrDnaType>

        <Electropherogram>
          <SampleData>
            <TfsdData>
              <RunName>RUN_20261207_01</RunName>
              <SampleFileName>PPF6C_2800M.hid</SampleFileName>
              <ElectropherogramDyeDataSet>
                <ElectropherogramDyeData>
                  <DyeName>FL</DyeName>
                  <DyeName>JOE</DyeName>
                  <DyeName>TMR-ET</DyeName>
                  <DyeName>CXR-ET</DyeName>
                  <DyeName>WEN</DyeName>
                </ElectropherogramDyeData>
              </ElectropherogramDyeDataSet>
              <ElectropherogramTimeDataSet>
                <ElectropherogramTimeData>
                  <TimeIntheRun>1000</TimeIntheRun>
                  <FluorescenceStrengths>
                    <FluorescenceStrength>125.0</FluorescenceStrength>
                    <FluorescenceStrength>14.0</FluorescenceStrength>
                    <FluorescenceStrength>9.0</FluorescenceStrength>
                    <FluorescenceStrength>11.0</FluorescenceStrength>
                    <FluorescenceStrength>42.0</FluorescenceStrength>
                  </FluorescenceStrengths>
                </ElectropherogramTimeData>
              </ElectropherogramTimeDataSet>
            </TfsdData>
            <TbpcData>
              <RunName>RUN_20261207_01</RunName>
              <SampleFileName>PPF6C_2800M.hid</SampleFileName>
              <CorrespondenceDataSet>
                <CorrespondenceData>
                  <TimeInTheRun>1420</TimeInTheRun>
                  <BasePairSize>100.0</BasePairSize>
                </CorrespondenceData>
              </CorrespondenceDataSet>
            </TbpcData>
            <PanelData>
              <PrimerSetName>PowerPlex Fusion 6C</PrimerSetName>
              <PanelAlleleDataSet>
                <PanelAlleleData>
                  <LocusName>D3S1358</LocusName>
                  <DyeName>FL</DyeName>
                  <MinAlleleSize>100.0</MinAlleleSize>
                  <MaxAlleleSize>150.0</MaxAlleleSize>
                  <NoiseRatio>0.05</NoiseRatio>
                </PanelAlleleData>
              </PanelAlleleDataSet>
            </PanelData>
            <BinData>
              <PrimerSetName>PowerPlex Fusion 6C</PrimerSetName>
              <BinLocusDataSet>
                <BinLocusData>
                  <LocusName>D3S1358</LocusName>
                  <BinCallDataSet>
                    <BinCallData>
                      <StrAlleleCall>
                        <StrOperator>Equal</StrOperator>
                        <StrAlleleCallNumber1>17</StrAlleleCallNumber1>
                      </StrAlleleCall>
                      <AverageBasePairSize>124.35</AverageBasePairSize>
                      <MinusDeviationBasePairSize>0.5</MinusDeviationBasePairSize>
                      <PlusDeviationBasePairSize>0.5</PlusDeviationBasePairSize>
                    </BinCallData>
                  </BinCallDataSet>
                </BinLocusData>
              </BinLocusDataSet>
            </BinData>
          </SampleData>
          <!-- При строгой валидации по печатной XSD далее следуют ReferenceData и MitoEpgData (см. разд. 3.1) -->
        </Electropherogram>
      </DnaTyping>
    </Representation>
  </Representations>
</Dna>
```

---

## 9. Сравнение с DDEM v0.9 и ориентиры для реализации в FragalyseQt

| Критерий | DDEM v0.9 | GB/T 26237.14—2023 (часть КЭ) |
| :--- | :--- | :--- |
| **Назначение** | Компактный импорт готовых STR-генотипов в национальную БД | Полный биометрический обмен: генотипы + сырые электрофореграммы + калибровка ILS + панели/бины + метаданные лаборатории/родословных |
| **Охват локусов** | Жёсткий enum (21 имя, только аутосомные STR + `AMEL`/`Amelogenin`) | Открытая строка `NameOfStrLocusMarker` + нормативное Приложение D.1 (28 аутосомных STR, 60 Y-STR, 35 X-STR) |
| **Модель аллелей и статусов** | Строка `<ALLELEVALUE>` (1–10 симв.), атрибут `ALLELEREQUIRED` | Числовые `StrAlleleCallNumber1`/`Number2` (`xs:float`), оператор `StrOperator` (`Equal`/`LowerLimit`/`UpperLimit`/`Range`), статус локуса `StrStatus` (`Normal`/`SilentAllele`/`NotDetermined`/`NotAnalysed`) |
| **Сырые данные КЭ** | Нет | Полная передача кривых флуоресценции и красителей (`TfsdData`), калибровки скан→п.н. (`TbpcData`), панелей (`PanelData`), бинов (`BinData`) и референсных дорожек (`ReferenceData`) |
| **Смеси и редкие случаи** | До 8 аллелей на локус, флаг `PARTIAL`, флаг `ALLELEREQUIRED` | Неограниченное число аллелей (`maxOccurs="unbounded"`), пороговые и интервальные операторы (`LowerLimit`/`UpperLimit`/`Range`), явное выделение `SilentAllele` и `NotDetermined` |
| **Экспорт из FragalyseQt** | Уже прямо покрывается таблицей вызванных аллелей (`peakalleles`) | Все ключевые сущности (`s.ch`, `s.x_plot`, `s.Dye`, `s.size_std`, `panel_markers`, `s.peakalleles`) уже присутствуют в `FileState` и `panelparser.py` и напрямую отображаются на `StrDnaType`/`YstrDnaType`, `TfsdData`, `TbpcData`, `PanelData` и `BinData` |

### Поэтапный план возможной поддержки в FragalyseQt

1. **Уровень 1 (STR-профиль):** экспорт/импорт `StrDnaType` и `YstrDnaType` (`StrLocusInformation`, `StrLocusHeader`, `StrAlleleCall` с `StrOperator` и `StrStatus`) из текущих результатов анализа (`FileState`) — включая поддержку Y-STR, неограниченного числа аллелей в смесях и явного статуса `SilentAllele`/`NotDetermined`.
2. **Уровень 2 (Калибровка + Панель/Бины):** добавление `TbpcData`, `PanelData` и `BinData` — делает XML самодостаточным для воспроизведения калибровки по ILS и аллельного коллинга без привязки к внешним файлам панелей.
3. **Уровень 3 (Полная электрофореграмма):** включение `TfsdData` (и при необходимости `ReferenceData` для аллельного ладдера) — из-за большого объёма XML на многотысячных массивах точек сканирования целесообразно делать опциональным флагом экспорта.
