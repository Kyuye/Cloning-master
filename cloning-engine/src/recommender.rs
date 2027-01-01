//! Action-Driven Cloning Strategy Auto-Recommender:
//! Analyzes the user's editing action (`Delete`, `Substitute`, `Insert`, `Subclone`) +
//! edit size + flanking unique restriction sites + `LabProfile` (`My Lab` vs `Universal`)
//! and returns a ranked recommendation list with clear biological/mathematical rationales.

#![forbid(unsafe_code)]

use crate::base::Base;
use crate::enzymes::{find_circular_sites, neb_standard_enzymes};
use crate::profiles::{CloningRoute, LabProfile};

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum EditAction {
    Delete,
    Substitute,
    Insert,
    Subclone,
}

impl EditAction {
    pub fn infer(del_len: usize, insert_len: usize) -> Self {
        if del_len > 0 && insert_len == 0 {
            EditAction::Delete
        } else if del_len == 0 && insert_len > 0 {
            EditAction::Insert
        } else if del_len >= 120 || insert_len >= 120 {
            EditAction::Subclone
        } else {
            EditAction::Substitute
        }
    }
}

#[derive(Clone, Debug)]
pub struct RouteRecommendation {
    pub route: CloningRoute,
    pub rank: usize,
    pub recommended: bool,
    pub available_in_lab: bool,
    pub title: &'static str,
    pub rationale: String,
    pub suggested_enzymes: Option<(&'static str, &'static str)>,
}

/// Finds the closest unique Type IIP restriction enzymes flanking `[del_start, del_end)`.
pub fn find_flanking_unique_enzymes(
    plasmid: &[Base],
    del_start: usize,
    del_end: usize,
) -> Option<(&'static str, &'static str)> {
    let mut left_best: Option<(&'static str, usize)> = None;
    let mut right_best: Option<(&'static str, usize)> = None;

    for enz in neb_standard_enzymes() {
        if enz.is_type_iis {
            continue;
        }
        let sites = find_circular_sites(plasmid, &enz);
        if sites.len() != 1 {
            continue;
        }
        let pos = sites[0];
        if pos <= del_start {
            let dist = del_start - pos;
            if dist <= 1500 && left_best.map_or(true, |b| dist < b.1) {
                left_best = Some((enz.name, dist));
            }
        } else if pos >= del_end {
            let dist = pos - del_end;
            if dist <= 1500 && right_best.map_or(true, |b| dist < b.1) {
                right_best = Some((enz.name, dist));
            }
        }
    }
    match (left_best, right_best) {
        (Some((l, _)), Some((r, _))) if l != r => Some((l, r)),
        _ => None,
    }
}

/// Recommends the mathematically optimal cloning method(s) based on the user's editing action,
/// edit length, plasmid restriction map, and `LabProfile` inventory.
pub fn recommend_cloning_routes(
    plasmid: &[Base],
    del_start: usize,
    del_end: usize,
    insert_len: usize,
    profile: &LabProfile,
) -> (EditAction, Vec<RouteRecommendation>) {
    let del_len = del_end.saturating_sub(del_start);
    let action = EditAction::infer(del_len, insert_len);
    let flanking_t4 = find_flanking_unique_enzymes(plasmid, del_start, del_end);
    let mut recs: Vec<RouteRecommendation> = Vec::new();

    match action {
        EditAction::Delete => {
            if profile.route_allowed(CloningRoute::PointSdmLiuNaismith) {
                recs.push(RouteRecommendation {
                    rank: 1,
                    recommended: true,
                    available_in_lab: true,
                    route: CloningRoute::PointSdmLiuNaismith,
                    title: "Deletion SDM (Liu–Naismith Partial Overlap + DpnI)",
                    rationale: format!(
                        "{del_len} bp 결실은 양측 경계 15 bp overlap으로 단일 Inverse PCR 후 DpnI 처리만으로 원형화가 가능합니다."
                    ),
                    suggested_enzymes: None,
                });
            }
            if profile.route_allowed(CloningRoute::SplitInsertOverlapCloner) {
                recs.push(RouteRecommendation {
                    rank: recs.len() + 1,
                    recommended: recs.is_empty(),
                    available_in_lab: true,
                    route: CloningRoute::SplitInsertOverlapCloner,
                    title: "Inverse PCR + ELPIS Overlap Cloner (37°C)",
                    rationale: "결실 PCR 후 Overlap Cloner로 원형화 효율을 높이는 대안입니다.".into(),
                    suggested_enzymes: None,
                });
            }
        }
        EditAction::Substitute | EditAction::Insert if insert_len <= 12 => {
            if profile.route_allowed(CloningRoute::PointSdmLiuNaismith) {
                recs.push(RouteRecommendation {
                    rank: 1,
                    recommended: true,
                    available_in_lab: true,
                    route: CloningRoute::PointSdmLiuNaismith,
                    title: "Point-In-Overlap Liu–Naismith SDM + NEB DpnI",
                    rationale: format!(
                        "{insert_len} bp 이하 편집은 15~18 bp overlap 내부에 안전하게 수용되며, 추가 조립 효소 없이 1-step PCR + DpnI로 완료됩니다."
                    ),
                    suggested_enzymes: None,
                });
            }
            if profile.route_allowed(CloningRoute::BackToBackKld) {
                recs.push(RouteRecommendation {
                    rank: recs.len() + 1,
                    recommended: false,
                    available_in_lab: true,
                    route: CloningRoute::BackToBackKld,
                    title: "Back-to-Back Inverse PCR + KLD",
                    rationale: "Universal 프로파일에서 사용 가능한 무중첩(0-overlap) 대안입니다.".into(),
                    suggested_enzymes: None,
                });
            }
        }
        EditAction::Substitute | EditAction::Insert if insert_len <= 60 => {
            if profile.route_allowed(CloningRoute::SplitInsertOverlapCloner) {
                recs.push(RouteRecommendation {
                    rank: 1,
                    recommended: true,
                    available_in_lab: true,
                    route: CloningRoute::SplitInsertOverlapCloner,
                    title: "Split-Insert Inverse PCR + ELPIS Overlap Cloner (37°C)",
                    rationale: format!(
                        "{insert_len} bp 삽입·치환은 양측 5'-tail에 분할 탑재하고 Core−Overlap ≥ +5°C 마진과 37°C 슬리피지 게이트를 통과시킨 뒤 ELPIS Overlap Cloner로 원형화하는 것이 가장 안정적입니다."
                    ),
                    suggested_enzymes: None,
                });
            }
            if profile.route_allowed(CloningRoute::SplitInsertSdmDirect) {
                recs.push(RouteRecommendation {
                    rank: recs.len() + 1,
                    recommended: recs.is_empty(),
                    available_in_lab: true,
                    route: CloningRoute::SplitInsertSdmDirect,
                    title: "Split-Insert Direct SDM (DpnI only)",
                    rationale: "조립 키트 없이 DpnI 직후 형질전환하는 경량 대안입니다 (높은 PCR 농도 필수).".into(),
                    suggested_enzymes: None,
                });
            }
            if profile.route_allowed(CloningRoute::BackToBackKld) {
                recs.push(RouteRecommendation {
                    rank: recs.len() + 1,
                    recommended: false,
                    available_in_lab: true,
                    route: CloningRoute::BackToBackKld,
                    title: "Back-to-Back Inverse PCR + KLD",
                    rationale: "Universal 프로파일 대안: 5'-overlap이 없어 반복 서열 슬리피지가 원천 0%입니다.".into(),
                    suggested_enzymes: None,
                });
            }
        }
        _ => {
            // Long insertion / gene swap (> 60 bp):
            // T4 Restriction-Ligation is Tier-1 (highest reliability!) whenever flanking unique sites exist!
            if let Some((le, re)) = flanking_t4 {
                if profile.route_allowed(CloningRoute::T4RestrictionLigation) {
                    recs.push(RouteRecommendation {
                        rank: 1,
                        recommended: true,
                        available_in_lab: true,
                        route: CloningRoute::T4RestrictionLigation,
                        title: "NEB T4 Restriction-Ligation (방향성 Double Digest — 최우선)",
                        rationale: format!(
                            "편집 양측에 고유 제한효소 자리({le} / {re})가 존재하여 가장 검증되고 실패율이 낮은 NEB T4 방향성 서브클로닝이 1순위입니다."
                        ),
                        suggested_enzymes: Some((le, re)),
                    });
                }
            }
            if profile.route_allowed(CloningRoute::MultiFragOverlapCloner) {
                let is_first = recs.is_empty();
                recs.push(RouteRecommendation {
                    rank: recs.len() + 1,
                    recommended: is_first,
                    available_in_lab: true,
                    route: CloningRoute::MultiFragOverlapCloner,
                    title: "2-Fragment Seamless Assembly (ELPIS Overlap Cloner 37°C)",
                    rationale: format!(
                        "{insert_len} bp 장쇄 삽입·교체를 제한효소 자리 제약 없이 벡터 선형화 + 인서트 PCR(양말단 15–20 bp overlap) 2-조각 조립으로 수행합니다."
                    ),
                    suggested_enzymes: None,
                });
            }
        }
    }

    // For medium edits (13..=60 bp), if flanking unique sites exist within 300 bp, also surface T4 as an equal peer option!
    if matches!(action, EditAction::Substitute | EditAction::Insert)
        && (13..=60).contains(&insert_len)
        && profile.route_allowed(CloningRoute::T4RestrictionLigation)
    {
        if let Some((le, re)) = flanking_t4 {
            recs.push(RouteRecommendation {
                rank: recs.len() + 1,
                recommended: false,
                available_in_lab: true,
                route: CloningRoute::T4RestrictionLigation,
                title: "NEB T4 Restriction-Ligation (고유 제한효소 교체)",
                rationale: format!(
                    "양측 고유 제한효소({le} / {re}) 구간을 인서트로 교체하는 고신뢰 T4 경로도 동급 선택지로 가능합니다."
                ),
                suggested_enzymes: Some((le, re)),
            });
        }
    }

    (action, recs)
}
