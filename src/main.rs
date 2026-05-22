use std::cmp::Ordering;
use std::fs;
use std::time::Duration;

use erdos_unit_distance::UnitDistanceSet;
use serde::{Deserialize, Serialize};

const DATA_URL: &str = "https://raw.githubusercontent.com/Sanofi-Public/CodonBERT/master/benchmarks/CodonBERT/data/fine-tune/mRNA_Stability.csv";
const MAX_RECORDS: usize = 750;
const OUTPUT_PATH: &str = "web/data.json";

fn main() -> Result<(), Box<dyn std::error::Error>> {
    println!("Fetching CodonBERT mRNA stability dataset...");
    let csv_text = reqwest::blocking::Client::builder()
        .timeout(Duration::from_secs(30))
        .build()?
        .get(DATA_URL)
        .send()?
        .error_for_status()?
        .text()?;

    let mut reader = csv::Reader::from_reader(csv_text.as_bytes());
    let records = reader
        .deserialize::<InputRecord>()
        .filter_map(Result::ok)
        .take(MAX_RECORDS)
        .enumerate()
        .map(SequencePoint::from_record)
        .collect::<Vec<_>>();

    let templates = build_templates();
    let matches = templates
        .iter()
        .map(|template| TemplateMatches {
            template: template.name.clone(),
            matches: find_best_matches(&records, template, 15),
        })
        .collect::<Vec<_>>();

    let output = OutputData {
        source_url: DATA_URL.to_owned(),
        records,
        templates: templates
            .into_iter()
            .map(|template| TemplateSummary {
                name: template.name,
                points: template.normalized_points,
            })
            .collect(),
        template_matches: matches,
    };

    fs::create_dir_all("web")?;
    fs::write(OUTPUT_PATH, serde_json::to_string_pretty(&output)?)?;
    println!(
        "Wrote {} records and {} template match sets to {OUTPUT_PATH}",
        output.records.len(),
        output.template_matches.len()
    );
    Ok(())
}

#[derive(Debug, Deserialize)]
struct InputRecord {
    #[serde(rename = "Sequence")]
    sequence: String,
    #[serde(rename = "Value")]
    value: f64,
    #[serde(rename = "Dataset")]
    dataset: String,
    #[serde(rename = "Split")]
    split: String,
}

#[derive(Clone, Debug, Serialize)]
struct SequencePoint {
    index: usize,
    sequence_prefix: String,
    length: usize,
    stability_value: f64,
    gc_fraction: f64,
    u_fraction: f64,
    purine_fraction: f64,
    dinucleotide_entropy: f64,
    x: f64,
    y: f64,
    dataset: String,
    split: String,
}

impl SequencePoint {
    fn from_record((index, record): (usize, InputRecord)) -> Self {
        let sequence = record.sequence.to_uppercase().replace('T', "U");
        let length = sequence.len();
        let gc_fraction = fraction_matching(&sequence, |base| matches!(base, 'G' | 'C'));
        let u_fraction = fraction_matching(&sequence, |base| base == 'U');
        let purine_fraction = fraction_matching(&sequence, |base| matches!(base, 'A' | 'G'));
        let dinucleotide_entropy = normalized_dinucleotide_entropy(&sequence);

        Self {
            index,
            sequence_prefix: sequence.chars().take(18).collect(),
            length,
            stability_value: record.value,
            gc_fraction,
            u_fraction,
            purine_fraction,
            dinucleotide_entropy,
            x: gc_fraction,
            y: record.value,
            dataset: record.dataset,
            split: record.split,
        }
    }
}

#[derive(Clone, Debug)]
struct Template {
    name: String,
    normalized_points: Vec<[f64; 2]>,
    normalized_distances: Vec<f64>,
}

#[derive(Debug, Serialize)]
struct OutputData {
    source_url: String,
    records: Vec<SequencePoint>,
    templates: Vec<TemplateSummary>,
    template_matches: Vec<TemplateMatches>,
}

#[derive(Debug, Serialize)]
struct TemplateSummary {
    name: String,
    points: Vec<[f64; 2]>,
}

#[derive(Debug, Serialize)]
struct TemplateMatches {
    template: String,
    matches: Vec<MatchResult>,
}

#[derive(Clone, Debug, Serialize)]
struct MatchResult {
    score: f64,
    center_index: usize,
    center_label: String,
    record_indices: Vec<usize>,
    normalized_points: Vec<[f64; 2]>,
}

fn build_templates() -> Vec<Template> {
    [
        (
            "Moser spindle".to_owned(),
            UnitDistanceSet::moser_spindle()
                .generate_points(7)
                .unwrap_or_default()
                .into_iter()
                .map(|point| point.to_array())
                .collect::<Vec<_>>(),
        ),
        (
            "Square grid 3x3".to_owned(),
            UnitDistanceSet::square_grid(3, 3)
                .generate_points(9)
                .unwrap_or_default()
                .into_iter()
                .map(|point| point.to_array())
                .collect::<Vec<_>>(),
        ),
        (
            "Triangular grid 10".to_owned(),
            UnitDistanceSet::triangular_grid()
                .generate_points(10)
                .unwrap_or_default()
                .into_iter()
                .map(|point| point.to_array())
                .collect::<Vec<_>>(),
        ),
    ]
    .into_iter()
    .filter_map(|(name, points)| {
        let normalized_points = normalize_points(&points)?;
        let normalized_distances = pairwise_distances(&normalized_points);
        Some(Template {
            name,
            normalized_points,
            normalized_distances,
        })
    })
    .collect()
}

fn find_best_matches(
    records: &[SequencePoint],
    template: &Template,
    limit: usize,
) -> Vec<MatchResult> {
    let count = template.normalized_points.len();
    let mut matches = records
        .iter()
        .map(|center| nearest_records(records, center, count))
        .filter_map(|candidate| score_candidate(candidate, template))
        .collect::<Vec<_>>();

    matches.sort_by(|left, right| {
        left.score
            .partial_cmp(&right.score)
            .unwrap_or(Ordering::Equal)
    });
    matches.dedup_by(|left, right| left.record_indices == right.record_indices);
    matches.truncate(limit);
    matches
}

fn nearest_records(
    records: &[SequencePoint],
    center: &SequencePoint,
    count: usize,
) -> Vec<SequencePoint> {
    let mut nearest = records.to_vec();
    nearest.sort_by(|left, right| {
        feature_distance(left, center)
            .partial_cmp(&feature_distance(right, center))
            .unwrap_or(Ordering::Equal)
    });
    nearest.truncate(count);
    nearest
}

fn score_candidate(candidate: Vec<SequencePoint>, template: &Template) -> Option<MatchResult> {
    let raw_points = candidate
        .iter()
        .map(|record| [record.x, record.y])
        .collect::<Vec<_>>();
    let normalized_points = normalize_points(&raw_points)?;
    let distances = pairwise_distances(&normalized_points);
    let score = root_mean_square_error(&template.normalized_distances, &distances)?;
    let center = candidate.first()?;
    let record_indices = candidate
        .iter()
        .map(|record| record.index)
        .collect::<Vec<_>>();

    Some(MatchResult {
        score,
        center_index: center.index,
        center_label: format!(
            "{}... len {} stability {:.3}",
            center.sequence_prefix, center.length, center.stability_value
        ),
        record_indices,
        normalized_points,
    })
}

fn feature_distance(left: &SequencePoint, right: &SequencePoint) -> f64 {
    let length_left = (left.length as f64).ln();
    let length_right = (right.length as f64).ln();
    [
        left.gc_fraction - right.gc_fraction,
        left.u_fraction - right.u_fraction,
        left.purine_fraction - right.purine_fraction,
        left.dinucleotide_entropy - right.dinucleotide_entropy,
        (left.stability_value - right.stability_value) / 4.0,
        (length_left - length_right) / 4.0,
    ]
    .into_iter()
    .map(|delta| delta * delta)
    .sum::<f64>()
    .sqrt()
}

fn normalize_points(points: &[[f64; 2]]) -> Option<Vec<[f64; 2]>> {
    if points.is_empty() {
        return None;
    }
    let count = points.len() as f64;
    let centroid = points.iter().fold([0.0, 0.0], |acc, point| {
        [acc[0] + point[0] / count, acc[1] + point[1] / count]
    });
    let centered = points
        .iter()
        .map(|point| [point[0] - centroid[0], point[1] - centroid[1]])
        .collect::<Vec<_>>();
    let median = median_distance(&centered)?;

    (median > f64::EPSILON).then(|| {
        centered
            .into_iter()
            .map(|point| [point[0] / median, point[1] / median])
            .collect()
    })
}

fn pairwise_distances(points: &[[f64; 2]]) -> Vec<f64> {
    let mut distances = points
        .iter()
        .enumerate()
        .flat_map(|(index, left)| {
            points.iter().skip(index + 1).map(move |right| {
                ((left[0] - right[0]).powi(2) + (left[1] - right[1]).powi(2)).sqrt()
            })
        })
        .collect::<Vec<_>>();
    distances.sort_by(|left, right| left.partial_cmp(right).unwrap_or(Ordering::Equal));
    distances
}

fn root_mean_square_error(left: &[f64], right: &[f64]) -> Option<f64> {
    (left.len() == right.len() && !left.is_empty()).then(|| {
        let sum = left
            .iter()
            .zip(right.iter())
            .map(|(a, b)| (a - b).powi(2))
            .sum::<f64>();
        (sum / left.len() as f64).sqrt()
    })
}

fn median_distance(points: &[[f64; 2]]) -> Option<f64> {
    let distances = pairwise_distances(points);
    distances.get(distances.len() / 2).copied()
}

fn fraction_matching(sequence: &str, predicate: impl Fn(char) -> bool) -> f64 {
    if sequence.is_empty() {
        return 0.0;
    }
    sequence.chars().filter(|base| predicate(*base)).count() as f64 / sequence.len() as f64
}

fn normalized_dinucleotide_entropy(sequence: &str) -> f64 {
    if sequence.len() < 2 {
        return 0.0;
    }
    let mut counts = [0usize; 16];
    for pair in sequence.as_bytes().windows(2) {
        if let (Some(left), Some(right)) = (base_index(pair[0]), base_index(pair[1])) {
            counts[left * 4 + right] += 1;
        }
    }
    let total = counts.iter().sum::<usize>() as f64;
    if total == 0.0 {
        return 0.0;
    }
    let entropy = counts
        .into_iter()
        .filter(|count| *count > 0)
        .map(|count| {
            let p = count as f64 / total;
            -p * p.log2()
        })
        .sum::<f64>();
    entropy / 16.0_f64.log2()
}

fn base_index(base: u8) -> Option<usize> {
    match base {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'U' => Some(3),
        _ => None,
    }
}
