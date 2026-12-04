%% main.m — Reproduces all Project 1 figures in one command
clear; clc; close all;
addpath('src');

fprintf('Running Project 1: Part A - Rayleigh Validation...\n');
validate_rayleigh();

% --- Teammates will uncomment/add their modules below ---
% validate_rician();
% run_tdl_channel();
% run_partB_link();
% run_partC_ai();