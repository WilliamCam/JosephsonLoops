using SymbolicUtils.Rewriters

remove_slow_d2_rule_1 = @acrule (~c * D(~a)) => 0.0
remove_slow_d2_rule_2 = @acrule (D(~a)) => 0.0
remove_slow_d2_rewriter = [remove_slow_d2_rule_1, remove_slow_d2_rule_2] |> Chain |> Postwalk
