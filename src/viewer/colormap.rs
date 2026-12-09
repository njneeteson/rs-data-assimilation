//! Colormaps as evenly spaced colour stops, linearly interpolated.
//!
//! The perceptually uniform maps (viridis, plasma, inferno, magma,
//! cividis) are the matplotlib ones; turbo is Google's improved rainbow;
//! cool-warm (Moreland 2009) and red-blue are diverging maps for signed
//! quantities such as vorticity. Jet is included because people ask for
//! it, not because it is a good choice.

use crate::egui::Color32;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Colormap {
    Viridis,
    Plasma,
    Inferno,
    Magma,
    Cividis,
    Turbo,
    CoolWarm,
    RedBlue,
    Grey,
    Jet,
}

impl Colormap {
    pub const ALL: [Colormap; 10] = [
        Colormap::Viridis,
        Colormap::Plasma,
        Colormap::Inferno,
        Colormap::Magma,
        Colormap::Cividis,
        Colormap::Turbo,
        Colormap::CoolWarm,
        Colormap::RedBlue,
        Colormap::Grey,
        Colormap::Jet,
    ];

    pub fn name(self) -> &'static str {
        match self {
            Colormap::Viridis => "viridis",
            Colormap::Plasma => "plasma",
            Colormap::Inferno => "inferno",
            Colormap::Magma => "magma",
            Colormap::Cividis => "cividis",
            Colormap::Turbo => "turbo",
            Colormap::CoolWarm => "cool-warm",
            Colormap::RedBlue => "red-blue",
            Colormap::Grey => "grey",
            Colormap::Jet => "jet",
        }
    }

    /// Diverging maps suit fields centred on zero.
    pub fn is_diverging(self) -> bool {
        matches!(self, Colormap::CoolWarm | Colormap::RedBlue)
    }

    fn stops(self) -> &'static [u32] {
        match self {
            Colormap::Viridis => &[0x440154, 0x472c7a, 0x3b518b, 0x2c718e, 0x21908d, 0x27ad81, 0x5cc863, 0xaadc32, 0xfde725],
            Colormap::Plasma => &[0x0d0887, 0x5302a3, 0x8b0aa5, 0xb83289, 0xdb5c68, 0xf48849, 0xfebd2a, 0xf0f921],
            Colormap::Inferno => {
                &[0x000004, 0x1b0c41, 0x4a0c6b, 0x781c6d, 0xa52c60, 0xcf4446, 0xed6925, 0xfb9b06, 0xf7d13d, 0xfcffa4]
            }
            Colormap::Magma => {
                &[0x000004, 0x180f3d, 0x440f76, 0x721f81, 0x9e2f7f, 0xcd4071, 0xf1605d, 0xfd9668, 0xfeca8d, 0xfcfdbf]
            }
            Colormap::Cividis => {
                &[0x00224e, 0x123570, 0x3b496c, 0x575d6d, 0x707173, 0x8a8779, 0xa69d75, 0xc4b56c, 0xe4cf5b, 0xfee838]
            }
            Colormap::Turbo => &[
                0x30123b, 0x4145ab, 0x4675ed, 0x39a2fc, 0x1bcfd4, 0x24eca6, 0x61fc6c, 0xa4fc3b, 0xd1e834, 0xf3c63a,
                0xfe9b2d, 0xf36315, 0xd93806, 0xb11901, 0x7a0403,
            ],
            Colormap::CoolWarm => &[0x3b4cc0, 0x6788ee, 0x9abbff, 0xc9d7f0, 0xedd1c2, 0xf7a889, 0xe26952, 0xb40426],
            Colormap::RedBlue => {
                &[0x2166ac, 0x4393c3, 0x92c5de, 0xd1e5f0, 0xf7f7f7, 0xfddbc7, 0xf4a582, 0xd6604d, 0xb2182b]
            }
            Colormap::Grey => &[0x000000, 0xffffff],
            Colormap::Jet => &[0x00007f, 0x0000ff, 0x007fff, 0x00ffff, 0x7fff7f, 0xffff00, 0xff7f00, 0xff0000, 0x7f0000],
        }
    }

    /// Colour at `t` in [0, 1] (clamped); `reversed` flips the map.
    pub fn color(self, t: f64, reversed: bool) -> Color32 {
        let t = if t.is_finite() { t.clamp(0.0, 1.0) } else { 0.0 };
        let t = if reversed { 1.0 - t } else { t };
        let stops = self.stops();
        let x = t * (stops.len() - 1) as f64;
        let i = (x.floor() as usize).min(stops.len() - 2);
        let f = x - i as f64;
        lerp(rgb(stops[i]), rgb(stops[i + 1]), f)
    }
}

fn rgb(hex: u32) -> [f64; 3] {
    [((hex >> 16) & 0xff) as f64, ((hex >> 8) & 0xff) as f64, (hex & 0xff) as f64]
}

fn lerp(a: [f64; 3], b: [f64; 3], f: f64) -> Color32 {
    let c = |i: usize| (a[i] + (b[i] - a[i]) * f).round() as u8;
    Color32::from_rgb(c(0), c(1), c(2))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ends_match_the_stops() {
        assert_eq!(Colormap::Grey.color(0.0, false), Color32::BLACK);
        assert_eq!(Colormap::Grey.color(1.0, false), Color32::WHITE);
        assert_eq!(Colormap::Grey.color(1.0, true), Color32::BLACK);
        assert_eq!(Colormap::Viridis.color(2.0, false), Color32::from_rgb(0xfd, 0xe7, 0x25));
    }
}
