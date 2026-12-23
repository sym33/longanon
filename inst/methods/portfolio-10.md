# Zehn Verfahren, drei Hauptvergleiche

Version 0.8.0 wählt zehn vorhandene Konstruktionen aus und ergänzt gemeinsame
Evaluationsfunktionen. Es werden keine zehn neuen Algorithmen behauptet.
`longitudinal_methods()` enthält Quellen, APIs, Domänen und Grenzen;
`method_portfolio()` erhält den historischen zwanzigteiligen Forschungskatalog.

| ID | Verfahren | Eigenständiges Arbeitsprinzip | Freigabe |
|---|---|---|---|
| T01 | STS | Gruppieren nach tatsächlichen zeitlichen Steigungen | individuelle numerische Kurven |
| T02 | LDA / A-GS | Sequenzalignment, hierarchische Generalisierung, Löschung | generalisierte QID-Historien |
| T03 | TLKC | Suppression verletzender zeitlicher Wissensmuster | Ereignishistorien |
| T04 | k-MM | ganzzahlige Minimierung von QID-Bewegungen im Personeninzidenzmodell | modifizierte Panel-QIDs |
| T05 | Patienten-Mondrian | rekursive Partitionierung und Intervallgeneralisierung | vollständige Intervallvektoren |
| T06 | Shift-and-Truncate | personenfeste Zeitverschiebung und Randentfernung | Zeitmaskierung, keine Anonymitätsgarantie |
| T07 | FLIP | spektrale Allpass-Filterung unter stationärem Modell | numerische Modellvariante |
| T08 | m-Invariance | zustandsbehaftete Signaturen mit Gegenfälschungen | wiederholte Snapshots mit unveränderlichem sensiblem Label |
| T09 | funktionaler DP-Mittelwert | Personenbeitragsbegrenzung und Gauß-Rauschen | aggregierte Funktion, keine Mikrodaten |
| T10 | Zustands-Randomized-Response | lokale kategoriale Randomisierung mit Zeitkomposition | Zustände auf öffentlichem Gitter |

T01–T03 sind der Hauptvergleich im Paper. T04–T10 erweitern den Paketumfang,
werden aber nicht in eine scheinbar gemeinsame Privacy-Rangliste gezwungen.
Zehn Arbeitsprinzipien bedeuten weder zehn universell verschiedene
Privacy-Begriffe noch zehn originär longitudinale Erfindungen. k-MM und
Mondrian sind ausdrücklich an ihre konkrete Personenrepräsentation gebunden.
DP ist ein anderer Schutzansatz als k-Multiplizität. T09 kann keine
personenspezifische Analyse freigegebener Mikrodaten ermöglichen. T10 schützt
nicht die öffentliche Kohortenzugehörigkeit. T06 bleibt eine schwache Referenz.
FLIP ist weiterhin eine numerische Modellvariante ohne allgemeines
Finite-Window-Zertifikat; SANT ist nur als einmalige Konstruktion implementiert.

## Drei Datenszenarien, zwei Datenbereiche

Reguläre numerische Messungen und personenspezifisch unregelmäßige Messungen
bilden einen Bereich. Ereignisfolgen bilden den zweiten. Alle drei Szenarien
bleiben im Paket. Es gibt keine Behauptung, dass jedes Verfahren alle unterstützt.
Insbesondere ist ein gemeinsames ungleichabständiges Gitter keine
personenspezifische Unregelmäßigkeit. LDA verarbeitet Hierarchiecodes;
kontinuierliche Werte dafür benötigen eine ausdrücklich öffentliche Kodierung.

## Evaluation

`longitudinal_metrics()` registriert drei Risikodimensionen:

1. Teilverlaufs-Verknüpfbarkeit: `audit_subsequence()` misst kompatible Kandidaten,
   keine beobachtete Reidentifikation. Weitere generalisierte Musterprüfungen
   erfolgen mit `audit_longitudinal_knowledge()` und `audit_tlkc()`.
2. Membership: `audit_longitudinal_membership()` benutzt einen festgelegten
   Präfixangriff, unabhängige Hilfspersonen zur Kalibrierung und getrennte
   Testpersonen. Zeit-/Wertabstände werden aus Hilfsdaten skaliert;
   zeitliche Zuordnung erfolgt ordnungserhaltend. Bei Schwellenties wird die
   erwartete randomisierte Akzeptanz berichtet. Tatsächliche Test-FPR steht
   neben TPR/AUC. Die ergänzende Pilot-Angriffssuite bietet Niveau/Änderungen.
3. Attributinferenz: `audit_longitudinal_attribute()` vergleicht die Vorhersage
   des nächsten beobachteten Werts aus einem bekannten Präfix mit und ohne
   Freigabe. Die Baseline verwendet nur unabhängige Hilfsverläufe. Es handelt
   sich um Besuchsreihenfolge, nicht einen identischen Prognosezeithorizont.

`evaluate_longitudinal()` ordnet deskriptive Kennzahlen vier Utility-Dimensionen
zu: zeitliche Abhängigkeit, individuelle Veränderung, Beobachtungsprozess und
wissenschaftliche Schlussfolgerungen. Wiederholte Kohorten, Bias und
Intervallabdeckung benötigen `compare_statistical_analyses()`. Ereignisse
verwenden Übergänge und geordnete Progressionsgrenzen statt numerischer Steigungen.

Die allgemeinen neuen Angriffe verarbeiten reguläre, unregelmäßige und
punktgenaue Ereignishistorien; sie konvertieren keine generalisierten
LDA/TLKC-Ausgaben in erfundene Punktwerte. Für diese bleiben native
Muster-/Progressionsprüfungen erforderlich. Die Module sind keine vollständige
Angreiferbibliothek, keine sichere Freigabeentscheidung und kein globaler Score.
Berichte sind privat und werden nicht durch den Schutz einer Freigabe abgedeckt.
Keine Sensitivität, MAR-Eigenschaft oder latente Fehlwerte werden aus beobachteten
Besuchslücken abgeleitet. Leere Historien brauchen vollständige Personenroster.

## Reproduktion

```r
longitudinal_methods()
longitudinal_metrics()
source(system.file("examples", "ten-methods.R", package="longanon"))
```

`inst/benchmarks/longitudinal-design.R` reproduziert das Gegenbeispiel:
16 Personen, 64 Messzeitpunkte, pro Zeitpunkt Multiplizität acht, vollständige
Historien jeweils einzigartig. Zeilenweise skalare MDAV lässt die Binärwerte
unverändert; Patientenvektor-MDAV und STS erreichen vollständiges k >= 2.
Alle erhalten die Mittelkurve exakt. Das ist eine logische Schutzgrenze,
kein künstlicher Membership-Versuch mit anders verteilten Nichtmitgliedern.
