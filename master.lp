\ Model master_problem
\ LP format - for model browsing. Use MPS format to capture full model detail.
\ Signature: 0x42994c41128b0005
Maximize
  74 lambda_0_1 + 30 lambda_1_1 + 42 lambda_2_1 + 17 lambda_3_1
   + 10 lambda_4_1 + 9 lambda_5_1 + 74 lambda_0_2 + 24 lambda_1_2
   + 42 lambda_2_2 + 9 lambda_3_2 + 10 lambda_4_2 + 9 lambda_5_2
   + 70 lambda_0_3 + 28 lambda_1_3 + 14 lambda_3_3 + 8 lambda_5_3
   + 63 lambda_0_4 + 27 lambda_1_4 + 11 lambda_3_4 + 68 lambda_0_5
   + 11 lambda_1_5 + 17 lambda_3_5 + 74 lambda_0_6 + 19 lambda_1_6
   + 17 lambda_3_6 + 64 lambda_0_7 + 21 lambda_1_7 + 8 lambda_3_7
   + 72 lambda_0_8 + 20 lambda_1_8 + 17 lambda_3_8 + 74 lambda_0_9
   + 30 lambda_1_9 + 11 lambda_3_9 + 74 lambda_0_10 + 28 lambda_1_10
   + 14 lambda_3_10 + 66 lambda_0_11 + 20 lambda_1_11 + 67 lambda_0_12
   + 72 lambda_0_13 + 74 lambda_0_14 + 70 lambda_0_15 + 70 lambda_0_16
   + 69 lambda_0_17 + 71 lambda_0_18
Subject To
 conv_0: lambda_0_0 + lambda_0_1 + lambda_0_2 + lambda_0_3 + lambda_0_4
   + lambda_0_5 + lambda_0_6 + lambda_0_7 + lambda_0_8 + lambda_0_9
   + lambda_0_10 + lambda_0_11 + lambda_0_12 + lambda_0_13 + lambda_0_14
   + lambda_0_15 + lambda_0_16 + lambda_0_17 + lambda_0_18 <= 1
 link_0_0: - z_0 + lambda_0_0 + lambda_0_1 + lambda_0_3 + lambda_0_5
   + lambda_0_8 + lambda_0_9 + lambda_0_14 + lambda_0_16 = 0
 link_0_1: - z_1 + lambda_0_0 + lambda_0_1 + lambda_0_5 + lambda_0_6
   + lambda_0_10 + lambda_0_11 + lambda_0_12 + lambda_0_13 + lambda_0_16
   + lambda_0_17 + lambda_0_18 = 0
 link_0_2: - z_2 + lambda_0_0 + lambda_0_2 + lambda_0_3 + lambda_0_5
   + lambda_0_7 + lambda_0_8 + lambda_0_9 + lambda_0_10 + lambda_0_14
   + lambda_0_15 = 0
 link_0_5: - z_5 + lambda_0_0 + lambda_0_1 + lambda_0_3 + lambda_0_4
   + lambda_0_5 + lambda_0_8 + lambda_0_10 + lambda_0_14 = 0
 link_0_7: - z_7 + lambda_0_0 + lambda_0_2 + lambda_0_4 + lambda_0_6
   + lambda_0_10 + lambda_0_13 + lambda_0_17 + lambda_0_18 = 0
 link_0_8: - z_8 + lambda_0_0 + lambda_0_1 + lambda_0_3 + lambda_0_6
   + lambda_0_7 + lambda_0_8 + lambda_0_10 + lambda_0_12 + lambda_0_18 = 0
 link_0_9: - z_9 + lambda_0_0 + lambda_0_1 + lambda_0_3 + lambda_0_5
   + lambda_0_8 + lambda_0_10 + lambda_0_12 + lambda_0_14 + lambda_0_17
   + lambda_0_18 = 0
 link_0_13: - z_13 + lambda_0_0 + lambda_0_2 + lambda_0_4 + lambda_0_7
   + lambda_0_8 + lambda_0_9 + lambda_0_11 + lambda_0_14 + lambda_0_15
   + lambda_0_16 = 0
 conv_1: lambda_1_0 + lambda_1_1 + lambda_1_2 + lambda_1_3 + lambda_1_4
   + lambda_1_5 + lambda_1_6 + lambda_1_7 + lambda_1_8 + lambda_1_9
   + lambda_1_10 + lambda_1_11 <= 1
 link_1_1: - z_1 + lambda_1_0 + lambda_1_2 + lambda_1_3 + lambda_1_5
   + lambda_1_6 + lambda_1_7 + lambda_1_8 + lambda_1_9 = 0
 link_1_7: - z_7 + lambda_1_0 + lambda_1_2 + lambda_1_4 + lambda_1_5
   + lambda_1_6 + lambda_1_7 + lambda_1_8 + lambda_1_9 + lambda_1_10 = 0
 link_1_8: - z_8 + lambda_1_0 + lambda_1_2 + lambda_1_3 + lambda_1_4
   + lambda_1_7 + lambda_1_9 + lambda_1_11 = 0
 link_1_13: - z_13 + lambda_1_0 + lambda_1_3 + lambda_1_4 + lambda_1_5
   + lambda_1_6 + lambda_1_7 + lambda_1_8 + lambda_1_9 = 0
 link_1_4: - z_4 + lambda_1_0 + lambda_1_2 + lambda_1_3 + lambda_1_4
   + lambda_1_8 + lambda_1_9 = 0
 link_1_12: - z_12 + lambda_1_0 + lambda_1_1 + lambda_1_6 + lambda_1_10
   + lambda_1_11 = 0
 conv_2: lambda_2_0 + lambda_2_1 + lambda_2_2 <= 1
 link_2_1: - z_1 + lambda_2_0 + lambda_2_2 = 0
 link_2_7: - z_7 + lambda_2_0 + lambda_2_2 = 0
 link_2_8: - z_8 + lambda_2_0 + lambda_2_2 = 0
 link_2_9: - z_9 + lambda_2_0 + lambda_2_2 = 0
 link_2_13: - z_13 + lambda_2_0 + lambda_2_2 = 0
 conv_3: lambda_3_0 + lambda_3_1 + lambda_3_2 + lambda_3_3 + lambda_3_4
   + lambda_3_5 + lambda_3_6 + lambda_3_7 + lambda_3_8 + lambda_3_9
   + lambda_3_10 <= 1
 link_3_0: - z_0 + lambda_3_0 + lambda_3_2 + lambda_3_4 + lambda_3_6
   + lambda_3_7 + lambda_3_8 + lambda_3_10 = 0
 link_3_2: - z_2 + lambda_3_0 + lambda_3_3 + lambda_3_4 + lambda_3_6
   + lambda_3_8 = 0
 link_3_5: - z_5 + lambda_3_0 + lambda_3_2 + lambda_3_3 + lambda_3_6
   + lambda_3_7 + lambda_3_8 + lambda_3_9 = 0
 link_3_4: - z_4 + lambda_3_0 + lambda_3_1 + lambda_3_5 + lambda_3_7
   + lambda_3_9 + lambda_3_10 = 0
 link_3_12: - z_12 + lambda_3_0 + lambda_3_2 + lambda_3_3 + lambda_3_4
   + lambda_3_5 + lambda_3_7 + lambda_3_8 = 0
 conv_4: lambda_4_0 + lambda_4_1 + lambda_4_2 <= 1
 link_4_0: - z_0 + lambda_4_0 + lambda_4_2 = 0
 link_4_8: - z_8 + lambda_4_0 + lambda_4_2 = 0
 conv_5: lambda_5_0 + lambda_5_1 + lambda_5_2 + lambda_5_3 <= 1
 link_5_1: - z_1 + lambda_5_0 + lambda_5_1 = 0
 link_5_2: - z_2 + lambda_5_0 + lambda_5_1 = 0
 link_5_7: - z_7 + lambda_5_0 + lambda_5_1 + lambda_5_3 = 0
Bounds
 z_0 <= 1
 z_1 <= 1
 z_2 <= 1
 z_5 <= 1
 z_7 <= 1
 z_8 <= 1
 z_9 <= 1
 z_13 <= 1
 z_4 <= 1
 z_12 <= 1
 lambda_0_0 <= 1
 lambda_1_0 <= 1
 lambda_2_0 <= 1
 lambda_3_0 <= 1
 lambda_4_0 <= 1
 lambda_5_0 <= 1
 lambda_0_1 <= 1
 lambda_1_1 <= 1
 lambda_2_1 <= 1
 lambda_3_1 <= 1
 lambda_4_1 <= 1
 lambda_5_1 <= 1
 lambda_0_2 <= 1
 lambda_1_2 <= 1
 lambda_2_2 <= 1
 lambda_3_2 <= 1
 lambda_4_2 <= 1
 lambda_5_2 <= 1
 lambda_0_3 <= 1
 lambda_1_3 <= 1
 lambda_3_3 <= 1
 lambda_5_3 <= 1
 lambda_0_4 <= 1
 lambda_1_4 <= 1
 lambda_3_4 <= 1
 lambda_0_5 <= 1
 lambda_1_5 <= 1
 lambda_3_5 <= 1
 lambda_0_6 <= 1
 lambda_1_6 <= 1
 lambda_3_6 <= 1
 lambda_0_7 <= 1
 lambda_1_7 <= 1
 lambda_3_7 <= 1
 lambda_0_8 <= 1
 lambda_1_8 <= 1
 lambda_3_8 <= 1
 lambda_0_9 <= 1
 lambda_1_9 <= 1
 lambda_3_9 <= 1
 lambda_0_10 <= 1
 lambda_1_10 <= 1
 lambda_3_10 <= 1
 lambda_0_11 <= 1
 lambda_1_11 <= 1
 lambda_0_12 <= 1
 lambda_0_13 <= 1
 lambda_0_14 <= 1
 lambda_0_15 <= 1
 lambda_0_16 <= 1
 lambda_0_17 <= 1
 lambda_0_18 <= 1
End
