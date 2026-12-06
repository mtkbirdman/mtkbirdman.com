<?php
// CLI-only fixture. Validates the allowlist for approved HTML; not an implementation of WP KSES.
if (PHP_SAPI !== 'cli') { http_response_code(403); exit; }
define('ABSPATH', __DIR__);
function add_shortcode($name, $callback) {}
function wp_enqueue_style(...$args) {}
function wp_enqueue_script(...$args) {}
function plugins_url($path, $file) { return 'https://quiz.test/' . $path; }
function esc_url($url) { return htmlspecialchars($url, ENT_QUOTES, 'UTF-8'); }
function esc_url_raw($url, $protocols = []) { return $url; }
function wp_json_encode($value, $flags = 0) { return json_encode($value, $flags); }
function wp_kses($html, $allowed, $protocols = []) {
    preg_match_all('~<([a-z][a-z0-9]*)(\s[^<>]*?)?/?>~i', $html, $matches, PREG_SET_ORDER);
    foreach ($matches as $m) {
        if (!array_key_exists($m[1], $allowed)) throw new RuntimeException('Disallowed tag: '.$m[1]);
        preg_match_all('~\s([a-z][a-z0-9-]*)\s*=~i', $m[2] ?? '', $attrs);
        foreach ($attrs[1] as $attr) {
            if (!array_key_exists($attr, $allowed[$m[1]])) throw new RuntimeException('Disallowed attribute: '.$attr);
        }
    }
    return $html;
}
require dirname(__DIR__) . '/ppl-hcg-quiz.php';
echo ppl_hcg_quiz_render();
