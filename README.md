# Graham Scan Rust

A simple implementation of the [Graham scan algorithm](https://en.wikipedia.org/wiki/Graham_scan) in rust.

This code is a learning experiment and wont be maintained, I will be using it in a [bevy](https://github.com/bevyengine/bevy) app replacing `Point` with glam's `Vec2`.

## The Algorithm

Finds the convex hull of a set of points on a 2D plane.

1. Finds the lowest point (leftmost if any are equal on the Y-axis), this becomes the pivot point for the following checks.
2. Sorts all points in counter-clockwise polar coordinates (where the pivot point is the center) using cross product for comparison.
3. Traverses all sorted points checking if they must take a left turn (CCW) to get to the next point, any points that take a right turn (CW) are discarded as they would make the shape concave.

