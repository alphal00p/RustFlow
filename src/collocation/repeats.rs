//! What is known about the stated errors where the points can miss something: whether the
//! growth of the equations between the points was tested.
/// Whether the points were tested for how the equations grow between them. The stated error
/// belongs to the written value, provided the points resolve the true solution: if the start
/// values belong to a smooth solution and the true ones do not, their errors can grow between
/// the points unseen, and no repeat with more points has to show it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ErrorGrowth {
    /// The zeros of the denominators are known, and in every cell the points show the growth
    /// of the errors to a tenth.
    Tested,
    /// The source does not know the zeros of its denominators.
    NotTested,
}

impl std::fmt::Display for ErrorGrowth {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let tested = match self {
            Self::Tested => "tested",
            Self::NotTested => "not tested",
        };
        write!(
            f,
            "The stated error belongs to the written value, provided the points resolve the true solution. The growth of the equations between the points: {tested}."
        )
    }
}
