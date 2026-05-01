# POKE Ref Performance Results

## Three-stage totals (cycles/op)

| variant | loops | keygen | enc | dec |
|---|---:|---:|---:|---:|
| poke_lvl1 | 10 | 164505336.40 | 39638816.40 | 56679566.40 |
| poke_lvl3 | 5 | 600387988.00 | 144592233.40 | 218972428.20 |
| poke_lvl5 | 5 | 1577327945.00 | 351474809.80 | 520616699.20 |

## Dlog vs theta strategy+eval, keygen+dec (cycles/op)

| variant | keygen_dlog35 | dec_dlog5 | dlog_total | keygen_theta | dec_theta | theta_total | dlog/theta |
|---|---:|---:|---:|---:|---:|---:|---:|
| poke_lvl1 | 38487234.00 | 8426940.80 | 46914174.80 | 19008441.80 | 18924193.80 | 37932635.60 | 1.24x |
| poke_lvl3 | 144808881.00 | 35269859.00 | 180078740.00 | 72276938.20 | 74014980.00 | 146291918.20 | 1.23x |
| poke_lvl5 | 356097081.80 | 81969646.20 | 438066728.00 | 176441242.60 | 180058428.00 | 356499670.60 | 1.23x |

## Dlog vs theta share of keygen+dec

| variant | keygen+dec_total | dlog_total_pct | theta_total_pct |
|---|---:|---:|---:|
| poke_lvl1 | 221182475.00 | 21.21% | 17.15% |
| poke_lvl3 | 819355864.60 | 21.98% | 17.85% |
| poke_lvl5 | 2097939697.20 | 20.88% | 16.99% |

## Dlog internal priority result

| routine | top_target | weil_odd_calls | monodromy_calls | biext_ladder_calls | fp2_dlog_calls |
|---|---|---:|---:|---:|---:|
| ec_dlog_weil_5 | weil_odd/monodromy/biext_ladder | 5 | 10 | 10 | 4 fp2_dlog_5e |
| ec_dlog_weil_35 | weil_odd/monodromy/biext_ladder | 5 | 10 | 10 | 4 fp2_dlog_35 |
