use std::cmp::Ordering;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Point {
    pub x: f32,
    pub y: f32,
}

impl Point {
    pub fn new(x: f32, y: f32) -> Self {
        Self { x, y }
    }
}

/// Calculates the convex hull of a collection of points using the Graham Scan algorithm.
/// Uses cross product to compare angles between points.
/// Returns `None` when points is empty.
pub fn graham_scan(mut points: Vec<Point>) -> Option<Vec<Point>> {
    if points.is_empty() {
        return None;
    }

    // Find the lowest leftmost point and remove it from points
    let p0 = find_lowest_point(&points);
    points.retain(|p| *p != p0);

    // Sort the points in counter-clockwise polar coordinates where p0 is the pivot/center
    sort_points(p0, &mut points);
    // Reinsert p0 at the very beginning as the start/end of the hull
    points.insert(0, p0);

    if points.len() <= 3 {
        return Some(points);
    }

    let mut index = 1;
    while index + 1 < points.len() {
        let cross = cross_product(points[index - 1], points[index], points[index + 1]);

        if points[index] == points[index - 1] {
            // Point is a duplicate of the previous one - remove it and continue with current index
            points.remove(index);
        } else if cross.abs() < 1e-10f32 || cross < 0.0 {
            // Point is collinear or takes a clockwise turn - remove and backtrack the index
            points.remove(index);
            if index > 1 {
                // Backtrack otherwise we may still end up with a concave point
                index -= 1;
            }
        } else {
            // Point takes a counter-clockwise turn - keep it and continue
            index += 1;
        }
    }

    // Catch last duplicate point if there is one
    if points[index] == points[index - 1] {
        points.remove(index);
    }

    Some(points)
}

/// Finds the lowest and leftmost point to use as the beginning and end of the hull.
///
/// # Panics
///
/// When points is empty, the caller should account for this beforehand.
fn find_lowest_point(points: &[Point]) -> Point {
    points
        .iter()
        .reduce(|p1, p2| {
            match p1.y.partial_cmp(&p2.y) {
                Some(Ordering::Equal) => {
                    // Take the leftmost point
                    if p1.x <= p2.x { p1 } else { p2 }
                }
                // p2 is below p1
                Some(Ordering::Greater) => p2,
                // p1 is below p2, or partial_cmp returned None
                _ => p1,
            }
        })
        .copied()
        .unwrap()
}

/// Sorts the points in counter-clockwise polar coordinates where p0 is essentially the center of
/// the coordinate system.
fn sort_points(p0: Point, points: &mut [Point]) {
    points.sort_by(|p1, p2| {
        let cross = cross_product(p0, *p1, *p2);

        if cross.abs() < 1e-10f32 {
            // Collinear points - sort by distance from p0
            let p1_dist = (p1.x - p0.x).powi(2) + (p1.y - p0.y).powi(2);
            let p2_dist = (p2.x - p0.x).powi(2) + (p2.y - p0.y).powi(2);
            p1_dist.partial_cmp(&p2_dist).unwrap()
        } else if cross > 0.0 {
            // p1 is counter-clockwise from p2
            Ordering::Less
        } else {
            // p1 is clockwise from p2
            Ordering::Greater
        }
    });
}

fn cross_product(pivot: Point, a: Point, b: Point) -> f32 {
    (a.x - pivot.x) * (b.y - pivot.y) - (a.y - pivot.y) * (b.x - pivot.x)
}

#[cfg(test)]
mod tests {
    use crate::sort_points;

    use super::{Point, find_lowest_point, graham_scan};

    #[test]
    fn starting_point_is_lowest_leftmost() {
        let points = vec![
            Point::new(1., 0.),
            Point::new(3., 0.),
            Point::new(3., -1.),
            Point::new(-2., -1.), // Lowest/leftmost
        ];

        let lowest_point = find_lowest_point(&points);
        assert_eq!(lowest_point, Point::new(-2., -1.));
    }

    #[test]
    fn sort_points_counter_clockwise_order() {
        let p0 = Point::new(0., 0.); // Lowest/leftmost

        let mut points = vec![
            Point::new(-2., 1.),  // third
            Point::new(-3., 0.5), // forth
            Point::new(0., 1.),   // second
            Point::new(1., 0.),   // first
        ];

        sort_points(p0, &mut points);

        let expected_points = vec![
            Point::new(1., 0.),
            Point::new(0., 1.),
            Point::new(-2., 1.),
            Point::new(-3., 0.5),
        ];

        assert_eq!(points, expected_points);
    }

    #[test]
    fn algorithm_removes_concave_points() {
        // Points are defined in counter-clockwise order for easier reasoning
        let p0 = Point::new(0., -1.);
        let a = Point::new(5., -1.);
        let b = Point::new(5., 5.);
        let c = Point::new(2., 3.); // Would make shape concave, should be removed
        let d = Point::new(2., 9.);
        let e = Point::new(-1., 5.); // Would make shape concave, should be removed
        let f = Point::new(-3., 5.);

        // Make point collection out of order to test counter-clockwise sorting
        let points = vec![b, p0, f, a, d, e, c];
        let hull = graham_scan(points).unwrap();

        // c and e have been removed
        let expected_hull = vec![p0, a, b, d, f];

        assert_eq!(hull, expected_hull);
    }

    #[test]
    fn correctly_backtracks_after_removing_point() {
        let points = vec![
            Point::new(57.5, 20.0),
            Point::new(17.5, 20.0),
            Point::new(17.5, -20.0),
            Point::new(57.5, -20.0),
            Point::new(-17.5, 20.0),
            Point::new(-57.5, 20.0),
            Point::new(-57.5, -20.0),
            Point::new(-17.5, -20.0),
            Point::new(20.0, 70.0),
            Point::new(-20.0, 70.0),
            Point::new(-20.0, 30.0),
            Point::new(20.0, 30.0),
            Point::new(20.0, -30.0),
            Point::new(-20.0, -30.0),
            Point::new(-20.0, -70.0),
            Point::new(20.0, -70.0),
        ];

        let hull = graham_scan(points).unwrap();

        let expected_hull = vec![
            Point::new(-20.0, -70.0),
            Point::new(20.0, -70.0),
            Point::new(57.5, -20.0),
            Point::new(57.5, 20.0),
            Point::new(20.0, 70.0),
            Point::new(-20.0, 70.0),
            Point::new(-57.5, 20.0),
            Point::new(-57.5, -20.0),
        ];

        assert_eq!(expected_hull, hull);
    }

    #[test]
    fn duplicate_points_are_removed() {
        let bottom_left = Point::new(0., 0.);
        let bottom_right = Point::new(1., 0.);
        let top_right = Point::new(1., 1.);
        let top_left = Point::new(0., 1.);

        let points = vec![
            bottom_left,
            bottom_right,
            bottom_left,
            bottom_right,
            top_left,
            top_right,
            top_left,
        ];

        let hull = graham_scan(points).unwrap();

        let expected_hull = vec![
            bottom_left,
            bottom_right,
            top_right,
            top_left,
        ];

        assert_eq!(hull, expected_hull);
    }

    #[test]
    fn collinear_points_are_removed() {
        // Bottom
        let bottom_left = Point::new(0., 0.);
        let bottom_middle = Point::new(0.5, 0.);
        let bottom_right = Point::new(1., 0.);
        // Middle right
        let middle_right_1 = Point::new(1., 0.3);
        let middle_right_2 = Point::new(1., 0.6);
        // Top
        let top_right = Point::new(1., 1.);
        let top_middle_1 = Point::new(0.8, 1.);
        let top_middle_2 = Point::new(0.4, 1.);
        let top_left = Point::new(0., 1.);
        // Middle left
        let middle_left_1 = Point::new(0., 0.9);
        let middle_left_2 = Point::new(0., 0.4);

        let points = vec![
            // Bottom
            bottom_left,
            bottom_middle,
            bottom_right,
            // Middle right
            middle_right_1,
            middle_right_2,
            // Top
            top_left,
            top_middle_1,
            top_middle_2,
            top_right,
            // Middle left
            middle_left_1,
            middle_left_2,
        ];

        let hull = graham_scan(points).unwrap();

        let expected_hull = vec![
            bottom_left,
            bottom_right,
            top_right,
            top_left,
        ];

        assert_eq!(hull, expected_hull);
    }
}
