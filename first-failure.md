# NAB plan 996 under the 20% band

Warm-up removed. The event IDs and half-open row intervals are zero-based. Each confirmation fixes both recorded endpoints.

**Eleven confirmed events**

ambient_temperature_system_failure#0, ambient_temperature_system_failure#1, cpu_utilization_asg_misconfiguration#0, ec2_cpu_utilization_825cc2#0, ec2_cpu_utilization_ac20cd#0, ec2_disk_write_bytes_1ef3de#0, ec2_disk_write_bytes_c0d644#0, ec2_network_in_257a54#0, elb_request_count_8c0756#0, iio_us-east-1_i-a2eb1cd9_NetworkIn#0, iio_us-east-1_i-a2eb1cd9_NetworkIn#1

At most 35 changes leave a worst lead of 0.000387057. With 36 changes the lead against numenta reaches -0.000120178. The table evaluates every detector on the same windows. AUROC means give each file equal weight.

|Detector|Nominal|Reversal|
|---|---:|---:|
|randomCutForest|0.592713211|0.590499748|
|windowedGaussian|0.560167682|0.562246333|
|numenta|0.538449946|0.590619927|
|knncad|0.531457970|0.535273025|
|relativeEntropy|0.504312013|0.504551357|
|bayesChangePt|0.503249574|0.502784168|

## Choosing one more confirmation

36 choices prevent every failure with 36 changes. Of these, 11 guarantee strict first place even without a cap. This statement assumes the selected event really is confirmed as recorded.

**Guarantees first place without a cap**

rogue_agent_key_hold#1, rogue_agent_key_updown#0, rogue_agent_key_updown#1, ec2_cpu_utilization_24ae8d#1, ec2_cpu_utilization_53ea38#0, ec2_cpu_utilization_5f5533#0, ec2_cpu_utilization_fe7f93#0, exchange-2_cpm_results#0, exchange-2_cpm_results#1, exchange-3_cpc_results#1, exchange-3_cpm_results#0

**Only postpones the first failure**

nyc_taxi#0 (to 37), nyc_taxi#1 (to 39), nyc_taxi#2 (to 39), nyc_taxi#3 (to 38), nyc_taxi#4 (to 37), rogue_agent_key_hold#0 (to 40), ec2_cpu_utilization_24ae8d#0 (to 40), ec2_cpu_utilization_5f5533#1 (to 40), ec2_cpu_utilization_fe7f93#1 (to 38), ec2_disk_write_bytes_c0d644#1 (to 37), ec2_disk_write_bytes_c0d644#2 (to 38), elb_request_count_8c0756#1 (to 39), grok_asg_anomaly#0 (to 41), grok_asg_anomaly#1 (to 37), grok_asg_anomaly#2 (to 39), rds_cpu_utilization_cc0c53#0 (to 38), rds_cpu_utilization_e47b3b#0 (to 40), rds_cpu_utilization_e47b3b#1 (to 39), exchange-3_cpc_results#0 (to 40), exchange-3_cpc_results#2 (to 40), exchange-4_cpc_results#0 (to 39), exchange-4_cpc_results#2 (to 40), exchange-4_cpm_results#0 (to 37), exchange-4_cpm_results#2 (to 39), exchange-4_cpm_results#3 (to 39)

The best single addition, rogue_agent_key_hold#1, guarantees 0.000906929.

For comparison, nyc_taxi#0 gives 0.000057501 through 36 changes, but at 37 changes admits -0.000283413.

## One shortest reversal

Each file lists all its windows in chronological order. A movement of either or both endpoints counts once.

|File|Nominal|Reversal|randomCutForest|numenta|
|---|---|---|---:|---:|
|ambient_temperature_system_failure|[2790,3153) [5249,5612)|[2790,3153) [5249,5612)|0.651737069|0.680344322|
|cpu_utilization_asg_misconfiguration|[15801,17300)|[15801,17300)|0.802049372|0.731813868|
|nyc_taxi|[5089,5296) [6330,6537) [7673,7880) [7981,8188) [9227,9434)|[5118,5255) [6371,6496) [7714,7921) [7957,8229) [9253,9463)|0.549186139|0.681722173|
|rogue_agent_key_hold|[387,482) [958,1053)|[368,488) [977,1059)|0.459464723|0.638746654|
|rogue_agent_key_updown|[1493,1758) [2127,2392)|[1546,1705) [2074,2445)|0.610066868|0.592819668|
|ec2_cpu_utilization_24ae8d|[2843,3044) [3073,3274)|[2883,3021) [3113,3314)|0.418974551|0.492339838|
|ec2_cpu_utilization_53ea38|[792,993) [1955,2156)|[832,999) [1955,2156)|0.526382673|0.628918016|
|ec2_cpu_utilization_5f5533|[567,768) [2226,2427)|[586,807) [2266,2388)|0.505091409|0.678188451|
|ec2_cpu_utilization_77c1ca|[1161,1564)|[1161,1564)|0.592443451|0.709898078|
|ec2_cpu_utilization_825cc2|[922,1265)|[922,1265)|0.715323369|0.514186485|
|ec2_cpu_utilization_ac20cd|[2770,3173)|[2770,3173)|0.691671144|0.507444989|
|ec2_cpu_utilization_fe7f93|[94,229) [1460,1595) [1931,2066)|[121,256) [1487,1569) [1931,2066)|0.551411588|0.479249634|
|ec2_disk_write_bytes_1ef3de|[1690,2163)|[1690,2163)|0.577670831|0.387154661|
|ec2_disk_write_bytes_c0d644|[1190,1325) [1635,1770) [2360,2495)|[1190,1325) [1662,1794) [2333,2522)|0.502247586|0.620068372|
|ec2_network_in_257a54|[833,1236)|[833,1236)|0.749097471|0.470842237|
|elb_request_count_8c0756|[79,280) [2978,3179)|[79,280) [3018,3166)|0.529151634|0.498125298|
|grok_asg_anomaly|[484,639) [799,954) [2983,3138)|[508,670) [775,985) [3012,3107)|0.489689022|0.603878828|
|iio_us-east-1_i-a2eb1cd9_NetworkIn|[32,95) [122,185)|[32,95) [122,185)|0.584326462|0.233828619|
|rds_cpu_utilization_cc0c53|[2376,2577) [2875,3076)|[2409,2537) [2875,3076)|0.754381009|0.805076351|
|rds_cpu_utilization_e47b3b|[242,443) [1881,2082)|[278,483) [1918,2122)|0.756581585|0.585088652|
|exchange-2_cpm_results|[322,403) [691,772)|[338,387) [707,781)|0.523214032|0.634815231|
|exchange-3_cpc_results|[41,92) [183,234) [722,773)|[51,82) [173,224) [726,764)|0.637654321|0.639530724|
|exchange-3_cpm_results|[815,968)|[822,945)|0.502253782|0.507636102|
|exchange-4_cpc_results|[94,149) [503,558) [1003,1058)|[95,160) [503,558) [1013,1057)|0.601482602|0.672877970|
|exchange-4_cpm_results|[101,142) [483,524) [1010,1051) [1135,1176)|[100,149) [483,524) [1018,1043) [1143,1168)|0.480941016|0.770902944|

The displayed decimals are rounded. The calculation uses exact fractions. Earlier caps are checked by review/check_counts.py and the local minima by review/check_spacings.py.
