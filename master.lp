\ Model master_problem
\ LP format - for model browsing. Use MPS format to capture full model detail.
Maximize
  21 lambda_0_1 + 25 lambda_1_1 + 10 lambda_2_1 + 2 lambda_3_1
   + 21 lambda_0_2 + 25 lambda_1_2 + 10 lambda_2_2 + 15 lambda_0_3
   + 15 lambda_1_3 + 2 lambda_3_3 + 22 lambda_1_4 + 2 lambda_3_4
   + 2 lambda_3_5
Subject To
 conv_0: lambda_0_0 + lambda_0_1 + lambda_0_2 + lambda_0_3 <= 1
 link_0_3: - z_3 + lambda_0_0 + lambda_0_2 + lambda_0_3 = 0
 link_0_4: - z_4 + lambda_0_0 + lambda_0_1 + lambda_0_3 = 0
 conv_1: lambda_1_0 + lambda_1_1 + lambda_1_2 + lambda_1_3 + lambda_1_4
   <= 1
 link_1_4: - z_4 + lambda_1_0 + lambda_1_1 + lambda_1_3 = 0
 link_1_0: - z_0 + lambda_1_0 + lambda_1_2 = 0
 link_1_5: - z_5 + lambda_1_0 + lambda_1_2 + lambda_1_3 = 0
 link_1_7: - z_7 + lambda_1_0 + lambda_1_1 + lambda_1_4 = 0
 conv_2: lambda_2_0 + lambda_2_1 + lambda_2_2 <= 1
 link_2_4: - z_4 + lambda_2_0 + lambda_2_1 = 0
 link_2_5: - z_5 + lambda_2_0 + lambda_2_1 = 0
 conv_3: lambda_3_0 + lambda_3_1 + lambda_3_2 + lambda_3_3 + lambda_3_4
   + lambda_3_5 <= 1
 link_3_3: - z_3 + lambda_3_0 + lambda_3_1 + lambda_3_5 = 0
 link_3_4: - z_4 + lambda_3_0 + lambda_3_2 + lambda_3_4 + lambda_3_5 = 0
 link_3_0: - z_0 + lambda_3_0 + lambda_3_3 + lambda_3_4 = 0
 link_3_7: - z_7 + lambda_3_0 + lambda_3_2 + lambda_3_3 + lambda_3_5 = 0
Bounds
 z_3 <= 1
 z_4 <= 1
 z_0 <= 1
 z_5 <= 1
 z_7 <= 1
 lambda_0_0 <= 1
 lambda_1_0 <= 1
 lambda_2_0 <= 1
 lambda_3_0 <= 1
 lambda_0_1 <= 1
 lambda_1_1 <= 1
 lambda_2_1 <= 1
 lambda_3_1 <= 1
 lambda_0_2 <= 1
 lambda_1_2 <= 1
 lambda_2_2 <= 1
 lambda_3_2 <= 1
 lambda_0_3 <= 1
 lambda_1_3 <= 1
 lambda_3_3 <= 1
 lambda_1_4 <= 1
 lambda_3_4 <= 1
 lambda_3_5 <= 1
End
