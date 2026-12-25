# run_E_family_absent.g
# =====================
# 중심 고정 전단군 E_m = { v -> v + phi(v) e_1 : phi 는 F_2^m 위의 일차형식, phi(e_1) = 0 } (위수 2^(m-1))를 A 로 하는 유형 (E_m, K) 을 나열한다.
# 노트 `2026-11-12_stabilizer_types.md` 3절 "일반 n (5)" 의 명제 F (E_m 위의 무한 족)와 열린 것 (가)가 쓴다.
#
# 사용: Read("작업폴더/scripts/type_driven_absent.g");
#       Read("작업폴더/scripts/run_E_family_absent.g");
#       RunE(5);        # type_driven_absent.g 의 ProcessA 로 K 를 나열하고 닫힘과 나타남을 가린다 (m = 5 는 단일 코어 약 37분)
#   SAT 재판정용 자료를 내려면 먼저 Read("작업폴더/scripts/export_cover_data.g"); 를 읽고
#       ExportE(5);     # scripts/check_cover_sat.py 가 읽는 C 줄을 낸다
# E_m 은 GL(m,2) 안에서 1 + E_{j1} (j = 2..m) 이 생성한다 (GroupsOfM 의 점 위 작용에서; 행벡터 v 에 v M 으로 작용하므로 v -> v + v_j e_1).
# 출력 줄 형식은 type_driven_absent.g 와 export_cover_data.g 를 보라. 류 번호 ci 는 0 으로 둔다(표시용).
#
# 2026-11-27. Claude가 쓴 코드이고 저자 검토 전이다.

EFamilyGroup := function(m)
  local G, gens, j, M;
  G := GroupsOfM(m);
  gens := [];
  for j in [2..m] do
    M := IdentityMat(m, GF(2));
    M[j][1] := Z(2)^0;
    Add(gens, Image(G.hom, M));
  od;
  return Group(gens);
end;

RunE := function(m)
  local E;
  E := EFamilyGroup(m);
  Print("# m=", m, " |E|=", Size(E), "\n");
  return RunA(m, E, 0);
end;

ExportE := function(m)
  local E;
  E := EFamilyGroup(m);
  Print("# m=", m, " |E|=", Size(E), "\n");
  return ExportSub(m, E, 0);
end;
